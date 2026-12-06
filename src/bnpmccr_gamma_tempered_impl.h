// Included inside native_gamma.cpp's anonymous namespace, after local_moves.
// Reuses the exact Gamma/copula transform likelihood and existing RJ maps.
struct GammaTtState {
  MarginState margin;
  std::shared_ptr<Value> value;
};
struct GammaTtCount {
  int attempted[3]={0,0,0}, accepted[3]={0,0,0};
  int evaluations=0, metric_builds=0, minK=0, maxK=0;
  int likelihood_hits=0, metric_hits=0;
  double prior_error=0, inverse_error=0;
};
double gamma_tt_logprior(SamplerState& owner,const MarginState& st) {
  Vec fixed(st.beta.begin(),st.beta.begin()+owner.p);
  Vec f=multiply(owner.fixed_U,fixed);
  double out=-0.5*dot_sum(f,f);
  Idx count=owner.counts(st.indicator);
  for(int q=0;q<owner.p;++q) {
    Idx columns_q;
    for(int j=owner.p+q*(owner.nb-1);j<owner.p+(q+1)*(owner.nb-1);++j)
      if(st.indicator[j]==1) columns_q.push_back(j);
    auto qr=owner.qr(columns_q);
    Vec eta=multiply(columns(owner.design,columns_q),subset(st.beta,columns_q));
    out += qr->log_volume-0.5*columns_q.size()*std::log(2*M_PI*st.g[q])
      -0.5*dot_sum(eta,eta)/st.g[q]
      +bnpmccr_knot::log_mass(owner.omega,owner.nb-2,count[q]);
  }
  return out;
}
std::string gamma_tt_mask(const SamplerState& owner,const Vec& g,int q) {
  std::string s;
  for(int j:owner.optional(q)) s.push_back(g[j]==1?'1':'0');
  return s;
}
void gamma_tempered_moves(SamplerState& owner,MarginState& st,const Vec& Rh,
                         Likelihood& likelihood,Environment tt,Environment knot_control,
                         int k,int iteration,int burnin,NumericMatrix& Z) {
  if(!enabled(tt,k-1)) return;
  List control=tt["control"];
  const int every=as<int>(control["every"]),steps=as<int>(control["steps"]);
  if(iteration%every || steps==0) return;
  const Idx blocks=as<Idx>(control["blocks"]);
  const Vec temperatures=vec(control["temperatures"]);
  const int inner=as<int>(control["inner"]);
  const double coefficient_scale=as<double>(control["coefficient_scale"]);
  const bool verify=as<bool>(control["verify"]);
  List bdcontrol=knot_control["control"];
  const double birth_scale=number(bdcontrol,"birth_scale"),prior_mix=number(bdcontrol,"prior_mix");
  // These caches are local to ONE margin transition. Shape, g, Rh, labels,
  // precision matrices and every OTHER latent column are fixed here. The
  // likelihood excludes this margin's own latent column, which may change.
  // Never retain either cache across iterations or across response margins.
  std::deque<Entry> values;
  const size_t value_limit=16u*1024u*1024u, metric_limit=64u*1024u*1024u;
  size_t value_bytes=0, metric_bytes=0;
  std::map<Idx,LocalMetric> metrics;
  std::deque<Idx> metric_order;
  auto remember=[&](const Vec& eta,const std::shared_ptr<Value>& value) {
    const size_t bytes=(eta.size()+value->z.size())*sizeof(double);
    if(bytes>value_limit) return;
    while(!values.empty()&&(values.size()>=128u||value_bytes+bytes>value_limit)) {
      value_bytes-=(values.front().eta.size()+values.front().value->z.size())*sizeof(double);
      values.pop_front();
    }
    values.push_back(Entry{eta,value});value_bytes+=bytes;
  };
  for(int block:blocks) for(int outer=1;outer<=steps;++outer) {
    Rcpp::checkUserInterrupt();
    const auto t0=std::chrono::steady_clock::now();
    const int q=block-1;
    const Idx pool=owner.optional(q);
    GammaTtCount counts;
    counts.minK=counts.maxK=owner.counts(st.indicator)[q];
    auto evaluate=[&](const Vec& eta) {
      for(auto it=values.rbegin();it!=values.rend();++it)
        if(exact(it->eta,eta)) {++counts.likelihood_hits;return it->value;}
      ++counts.evaluations;
      auto value=likelihood.evaluate(eta);
      remember(eta,value);
      return value;
    };
    auto evaluate_two=[&](const Vec& a,const Vec& b) {
      bool present=exact(a,b);
      for(const auto& entry:values)
        if(exact(entry.eta,a)||exact(entry.eta,b)){present=true;break;}
      if(present) {
        auto first=evaluate(a);auto second=evaluate(b);
        return std::make_pair(first,second);
      }
      auto pair=likelihood.evaluate_two(a,b);
      counts.evaluations+=2;remember(a,pair.first);remember(b,pair.second);
      return pair;
    };
    auto current_value=likelihood.get(st.eta);
    if(!current_value) current_value=evaluate(st.eta);
    else remember(st.eta,current_value);
    GammaTtState initial{st,current_value};
    auto move=[&](GammaTtState& x,double beta,int level) {
      const int type=sample_index(3); // Fixed, state-independent weights 1/3.
      ++counts.attempted[type];
      auto& cur=x.margin;
      MarginState proposed=cur;
      std::shared_ptr<Value> value;
      double lp=0,lk=0,lq=0,jac=0,selection=0;
      if(type==0) {
        if(pool.empty()) return;
        Idx active,inactive;
        for(int j:pool)(cur.indicator[j]==1?active:inactive).push_back(j);
        int K=active.size(),M=pool.size();
        double pb=birth_probability(K,M);
        bool birth=pb==1?true:pb==0?false:R::runif(0,1)<pb;
        const Idx& candidates=birth?inactive:active;
        int j=candidates[sample_index(candidates.size())];
        auto geo=owner.geometry(cur.indicator,j);
        Mapped common=birth?Mapped{cur.beta,cur.indicator,NA_REAL,0,true}
                           :owner.map(*geo,cur.beta,cur.indicator);
        Vec eta0=birth?cur.eta:owner.predictor(common.beta,common.indicator);
        auto v0=birth?x.value:evaluate(eta0);
        Vec curvature(Rh.size());
        for(size_t i=0;i<Rh.size();++i)
          curvature[i]=beta*Rh[i]*cur.reference_weight()*geo->unit[i]*geo->unit[i];
        Scale scale;
        scale.sd=birth_scale/std::sqrt(sum(curvature)+1/cur.g[q]);
        scale.prior_sd=std::sqrt(cur.g[q]);scale.mix=prior_mix;
        const double h=scale.sd;
        Vec plus=eta0,minus=eta0;
        for(size_t i=0;i<eta0.size();++i) {
          plus[i]+=h*geo->unit[i];minus[i]-=h*geo->unit[i];
        }
        auto pair=evaluate_two(plus,minus);
        auto vp=pair.first,vm=pair.second;
        const double score=beta*(vp->ll-vm->ll)/(2*h);
        const double precision=beta*(2*v0->ll-vp->ll-vm->ll)/(h*h)+1/cur.g[q];
        const double floor=0.1*(sum(curvature)+1/cur.g[q]);
        scale.precision=std::max(precision,floor);
        scale.mean=score/scale.precision;scale.sd=birth_scale/std::sqrt(scale.precision);
        require(R_FINITE(scale.mean)&&R_FINITE(scale.sd)&&scale.sd>0,"invalid Gamma tempered RJ proposal");
        double u=NA_REAL;
        if(birth) {
          bool prior=prior_mix==0?false:prior_mix==1?true:R::runif(0,1)<prior_mix;
          u=R::rnorm(prior?0:scale.mean,prior?scale.prior_sd:scale.sd);
        }
        Mapped mapped=owner.map(*geo,cur.beta,cur.indicator,u);
        proposed.beta=mapped.beta;proposed.indicator=mapped.indicator;
        proposed.eta=owner.predictor(proposed.beta,proposed.indicator);
        value=birth?evaluate(proposed.eta):v0;
        lp=owner.prior_ratio(*geo,cur.beta,proposed.beta,cur.g[q],birth);
        lk=owner.knot_ratio(proposed.indicator,cur.indicator);
        lq=(birth?-1:1)*logq(mapped.auxiliary,scale);
        jac=mapped.jacobian;selection=selection_ratio(K,M,birth);
        if(verify) {
          Mapped reverse=owner.map(*geo,proposed.beta,proposed.indicator,birth?NA_REAL:mapped.auxiliary);
          double err=maxabs(add(reverse.beta,cur.beta,-1))/(1+maxabs(cur.beta));
          counts.inverse_error=std::max(counts.inverse_error,err);
          require(exact(reverse.indicator,cur.indicator)&&err<1e-8,"Gamma tempered RJ inverse-map check");
          require(std::abs(selection+selection_ratio(birth?K+1:K-1,M,!birth))<1e-10,
                  "Gamma tempered RJ selection reversal check");
        }
      } else if(type==1) {
        Idx active,inactive;
        for(int j:pool)(cur.indicator[j]==1?active:inactive).push_back(j);
        if(active.empty()||inactive.empty()) return;
        int a=active[sample_index(active.size())],b=inactive[sample_index(inactive.size())];
        auto old=owner.geometry(cur.indicator,a);
        Mapped common=owner.map(*old,cur.beta,cur.indicator);
        auto next=owner.geometry(common.indicator,b);
        require(old->small==next->small,"Gamma tempered swap common model");
        double sign=dot_sum(old->unit,next->unit)<0?-1:1;
        Mapped mapped=owner.map(*next,common.beta,common.indicator,sign*common.auxiliary);
        proposed.beta=mapped.beta;proposed.indicator=mapped.indicator;
        proposed.eta=owner.predictor(proposed.beta,proposed.indicator);
        value=evaluate(proposed.eta);
        lp=owner.prior_ratio(*old,cur.beta,common.beta,cur.g[q],false)
          +owner.prior_ratio(*next,common.beta,proposed.beta,cur.g[q],true);
        lk=owner.knot_ratio(proposed.indicator,cur.indicator);
        jac=common.jacobian+mapped.jacobian;
        if(verify) {
          Mapped back0=owner.map(*next,proposed.beta,proposed.indicator);
          Mapped back=owner.map(*old,back0.beta,back0.indicator,sign*back0.auxiliary);
          double err=maxabs(add(back.beta,cur.beta,-1))/(1+maxabs(cur.beta));
          counts.inverse_error=std::max(counts.inverse_error,err);
          require(exact(back.indicator,cur.indicator)&&err<1e-8,"Gamma tempered swap inverse-map check");
        }
      } else {
        Idx key=selected(cur.indicator);key.push_back(-level);
        auto found=metrics.find(key);
        if(found==metrics.end()) {
          LocalMetric built=owner.metric(cur.indicator,cur.g,Rh,beta*cur.reference_weight());
          auto bytes=[](const LocalMetric& m) {
            size_t n=m.X.n_elem+m.U.n_elem+m.scale.size()+m.g.size();
            for(const auto& b:m.blocks)n+=b.n_elem;
            return n*sizeof(double);
          };
          const size_t size=bytes(built);
          while(!metric_order.empty()&&(metrics.size()>=128u||metric_bytes+size>metric_limit)) {
            auto old=metrics.find(metric_order.front());metric_bytes-=bytes(old->second);
            metrics.erase(old);metric_order.pop_front();
          }
          found=metrics.emplace(key,std::move(built)).first;
          metric_order.push_back(key);metric_bytes+=size;
          ++counts.metric_builds;
        } else ++counts.metric_hits;
        const LocalMetric& metric=found->second;
        Vec a=subset(cur.beta,metric.selected),b=a,noise=owner.noise(metric);
        int dimension=0;
        for(int j:metric.selected)
          if(j==q||(j>=owner.p+q*(owner.nb-1)&&j<owner.p+(q+1)*(owner.nb-1)))++dimension;
        const double scale=coefficient_scale*2.38/std::sqrt(double(dimension));
        for(size_t h=0;h<metric.selected.size();++h) {
          int j=metric.selected[h];
          if(j==q||(j>=owner.p+q*(owner.nb-1)&&j<owner.p+(q+1)*(owner.nb-1)))
            b[h]+=scale*noise[h];
          proposed.beta[j]=b[h];
        }
        proposed.eta=multiply(metric.X,b);
        value=evaluate(proposed.eta);
        lp=owner.local_prior(metric,b,a);
      }
      if(verify) {
        double direct=gamma_tt_logprior(owner,proposed)-gamma_tt_logprior(owner,cur);
        double err=std::abs(direct-lp-lk)/(1+std::abs(direct)+std::abs(lp+lk));
        counts.prior_error=std::max(counts.prior_error,err);
        require(err<1e-6,"Gamma tempered direct-prior verification");
      }
      const double ratio=beta*(value->ll-x.value->ll)+lp+lk+lq+jac+selection;
      require(!ISNAN(ratio),"undefined Gamma tempered inner MH ratio");
      if(std::log(R::runif(0,1))<std::min(0.0,ratio)) {
        ++counts.accepted[type];
        proposed.z=value->z;x.margin=std::move(proposed);x.value=value;
      }
      int K=owner.counts(x.margin.indicator)[q];
      counts.minK=std::min(counts.minK,K);counts.maxK=std::max(counts.maxK,K);
    };
    auto proposal=bnpmccr_tpath::propose(initial,temperatures,inner,
      [](const GammaTtState& x){return x.value->ll;},move);
    require(R_FINITE(proposal.log_ratio)&&proposal.algebra_error<1e-6*(1+std::abs(proposal.log_ratio)),
            "Gamma tempered path acceptance identity");
    const bool accepted=std::log(R::runif(0,1))<std::min(0.0,proposal.log_ratio);
    const bool changed=accepted&&(!exact(st.beta,proposal.state.margin.beta)||
                                  !exact(st.indicator,proposal.state.margin.indicator));
    const bool knot_changed=accepted&&!exact(st.indicator,proposal.state.margin.indicator);
    const int beforeK=owner.counts(st.indicator)[q],propK=owner.counts(proposal.state.margin.indicator)[q];
    const bool count_changed=accepted&&beforeK!=propK;
    const double jump=mean_square(add(proposal.state.margin.eta,st.eta,-1));
    const std::string before_mask=gamma_tt_mask(owner,st.indicator,q);
    const std::string proposal_mask=gamma_tt_mask(owner,proposal.state.margin.indicator,q);
    if(accepted) st=std::move(proposal.state.margin);
    auto selected_value=accepted?proposal.state.value:initial.value;
    likelihood.entries={{st.eta,selected_value}};
    for(int i=0;i<owner.n;++i) Z(i,k-1)=st.z[i];
    const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    const int attempted=counts.attempted[0]+counts.attempted[1]+counts.attempted[2];
    const int inner_accepted=counts.accepted[0]+counts.accepted[1]+counts.accepted[2];
    NumericVector increments=NumericVector::create(1,int(accepted),int(changed),int(knot_changed),
      int(count_changed),elapsed,counts.evaluations,attempted,inner_accepted,counts.metric_builds,accepted?jump:0,
      counts.likelihood_hits,counts.metric_hits);
    for(const char* name:{"summary","post_burnin"}) {
      if(std::string(name)=="post_burnin"&&iteration<=burnin) continue;
      NumericMatrix tab=tt[name];int row=(k-1)*owner.p+q;
      for(int j=0;j<tab.ncol();++j) tab(row,j)+=increments[j];
    }
    if(as<bool>(tt["record"])) {
      List row=basic_row(iteration,burnin,k,"gamma");
      put(row,"predictor_block",block);put(row,"substep",outer);
      put(row,"accepted",accepted);put(row,"state_changed",changed);put(row,"knots_changed",knot_changed);
      put(row,"K_before",beforeK);put(row,"K_proposal",propK);put(row,"K_after",accepted?propK:beforeK);
      put(row,"K_path_min",counts.minK);put(row,"K_path_max",counts.maxK);
      put(row,"before_mask",before_mask);put(row,"proposal_mask",proposal_mask);
      put(row,"after_mask",accepted?proposal_mask:before_mask);
      put(row,"log_ratio",proposal.log_ratio);put(row,"acceptance_probability",std::exp(std::min(0.0,proposal.log_ratio)));
      put(row,"likelihood_endpoint_delta",proposal.state.value->ll-initial.value->ll);
      put(row,"path_algebra_error",proposal.algebra_error);put(row,"max_direct_prior_error",counts.prior_error);
      put(row,"max_inverse_map_error",counts.inverse_error);
      put(row,"proposal_eta_jump_sq_mean",jump);put(row,"accepted_eta_jump_sq_mean",accepted?jump:0);
      put(row,"inner_rj_attempted",counts.attempted[0]);put(row,"inner_rj_accepted",counts.accepted[0]);
      put(row,"inner_swap_attempted",counts.attempted[1]);put(row,"inner_swap_accepted",counts.accepted[1]);
      put(row,"inner_coefficient_attempted",counts.attempted[2]);put(row,"inner_coefficient_accepted",counts.accepted[2]);
      put(row,"likelihood_evaluations",counts.evaluations);put(row,"metric_builds",counts.metric_builds);
      put(row,"likelihood_cache_hits",counts.likelihood_hits);put(row,"metric_cache_hits",counts.metric_hits);
      put(row,"elapsed_seconds",elapsed);record(tt,"trace","at",row);
    }
  }
}
