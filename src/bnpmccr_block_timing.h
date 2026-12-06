#ifndef BNPMCCR_BLOCK_TIMING_H
#define BNPMCCR_BLOCK_TIMING_H
// Single R thread only. One shared definition lives in opt7_timing.cpp.
// No clock, allocation, or RNG call occurs in a disabled Scope.
#include <chrono>
#include <cstdint>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <limits>
#include <array>
#include <stdexcept>
namespace bnpmccr_timing {
using Clock = std::chrono::steady_clock;
struct Node {
  int parent;
  std::string label, path;
  std::uint64_t calls=0;
  double inclusive=0, exclusive=0;
  std::array<int,4> recent{{-1,-1,-1,-1}};
};
struct Frame { int id; Clock::time_point start; double children=0; };
struct State {
  bool enabled=false, running=false, complete=false, valid=true;
  bool fast_lookup=true;
  // SPEED4: retain explicitly entered R-level timers, optionally omit native
  // fine-grained RAII scopes and their work counters. Numerical code is untouched.
  bool native_detail=true;
  std::uint64_t suppressed_native_scopes=0, suppressed_native_counts=0;
  std::array<int,4> root_recent{{-1,-1,-1,-1}};
  std::vector<std::string> labels;
  std::unordered_map<std::uint64_t,std::vector<int> > label_buckets;
  std::unordered_map<std::uint64_t,int> child_ids;
  std::vector<double*> counter_slots;
  int intern(const char* text) {
    if(!text) throw std::runtime_error("Null timing label.");
    std::uint64_t h=14695981039346656037ULL;
    for(const unsigned char* p=reinterpret_cast<const unsigned char*>(text);*p;++p){h^=*p;h*=1099511628211ULL;}
    auto b=label_buckets.find(h);
    if(b!=label_buckets.end())for(int id:b->second)if(labels[id]==text)return id;
    if(labels.size()>=static_cast<std::size_t>(std::numeric_limits<int>::max()))throw std::runtime_error("Too many timing labels.");
    const int id=static_cast<int>(labels.size());labels.emplace_back(text);counter_slots.push_back(nullptr);
    label_buckets[h].push_back(id);return id;
  }
  std::vector<Node> nodes;
  std::vector<Frame> stack;
  std::map<std::pair<int,std::string>,int> lookup;
  std::map<std::string,double> counters;
  void reset(bool on) {
    if(running) throw std::runtime_error("A block timing session is already active.");
    enabled=on;running=true;complete=false;valid=true;
    suppressed_native_scopes=0;suppressed_native_counts=0;
    nodes.clear();stack.clear();lookup.clear();counters.clear();
    labels.clear();label_buckets.clear();child_ids.clear();counter_slots.clear();root_recent.fill(-1);
    stack.reserve(64);nodes.reserve(256);label_buckets.reserve(128);child_ids.reserve(512);
  }
  int enter_reference(const std::string& label) {
    if(!enabled || !running) return -1;
    const int parent=stack.empty() ? -1 : stack.back().id;
    const auto key=std::make_pair(parent,label);
    auto it=lookup.find(key);int id;
    if(it==lookup.end()) {
      id=static_cast<int>(nodes.size());
      Node node;node.parent=parent;node.label=label;
      node.path=parent<0 ? label : nodes[parent].path+"/"+label;
      nodes.push_back(node);lookup.emplace(key,id);
    } else id=it->second;
    ++nodes[id].calls;
    Frame f;f.id=id;f.start=Clock::now();stack.push_back(f);
    return id;
  }
  int enter(const char* label) {
    if(!enabled || !running)return -1;
    if(!fast_lookup)return enter_reference(std::string(label));
    const int parent=stack.empty()?-1:stack.back().id;
    // Four recent children cover common repeated native timer sequences without
    // hashing or constructing a string. Compare CONTENT, never pointer identity.
    auto recent=parent<0?root_recent:nodes[parent].recent;
    for(int cached:recent)if(cached>=0 && nodes[cached].label==label) {
      ++nodes[cached].calls;Frame f;f.id=cached;f.start=Clock::now();stack.push_back(f);return cached;
    }
    const int lid=intern(label);
    const std::uint64_t key=(static_cast<std::uint64_t>(parent+1)<<32)|static_cast<std::uint32_t>(lid);
    auto it=child_ids.find(key);int id;
    if(it==child_ids.end()) {
      id=static_cast<int>(nodes.size());Node node;node.parent=parent;node.label=labels[lid];
      node.path=parent<0?node.label:nodes[parent].path+"/"+node.label;
      nodes.push_back(node);child_ids.emplace(key,id);
    } else id=it->second;
    recent[3]=recent[2];recent[2]=recent[1];recent[1]=recent[0];recent[0]=id;
    if(parent<0)root_recent=recent;else nodes[parent].recent=recent;
    ++nodes[id].calls;Frame f;f.id=id;f.start=Clock::now();stack.push_back(f);return id;
  }
  int enter(const std::string& label) {return enter(label.c_str());}
  void leave(int expected=-1) {
    if(!enabled || !running) return;
    if(stack.empty() || (expected>=0 && stack.back().id!=expected)) {
      valid=false;throw std::runtime_error("Unbalanced block timing scopes.");
    }
    const auto end=Clock::now();const Frame f=stack.back();stack.pop_back();
    const double seconds=std::chrono::duration<double>(end-f.start).count();
    nodes[f.id].inclusive+=seconds;
    nodes[f.id].exclusive+=seconds-f.children;
    if(!stack.empty()) stack.back().children+=seconds;
  }
  void finish(bool success) {
    if(!running) return;
    while(!stack.empty()) leave();
    complete=success;running=false;
  }
  void count(const char* key,double value=1) {
    if(!enabled || !running)return;
    if(!fast_lookup){counters[std::string(key)]+=value;return;}
    const int id=intern(key);
    if(!counter_slots[id])counter_slots[id]=&counters[labels[id]];
    *counter_slots[id]+=value;
  }
  void count(const std::string& key,double value=1) {count(key.c_str(),value);}
};
State& state();
class Scope {
  int id_;
public:
  explicit Scope(const char* label):id_(-1) {
    State& s=state();
    if(s.enabled && s.running) {
      if(s.native_detail) id_=s.enter(label);
      else ++s.suppressed_native_scopes;
    }
  }
  ~Scope() noexcept {
    if(id_>=0 && state().running) {
      try {state().leave(id_);} catch(...) {state().valid=false;}
    }
  }
  Scope(const Scope&)=delete;Scope& operator=(const Scope&)=delete;
};
inline void count(const char* key,double value=1) {
  State& s=state();if(s.enabled && s.running) {
    if(s.native_detail) s.count(key,value);
    else ++s.suppressed_native_counts;
  }
}
}
#endif
