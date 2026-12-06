# Isolated Gamma math worker

Source: R 4.5.0, src/nmath, https://svn.r-project.org/R/tags/R-4-5-0/src/nmath/ .
The .inc files and dpq.h retain their upstream source and copyright notices.
They are distributed under GPL version 2 or later. Original-download hashes
are in sources.json. The custom nmath.h prefixes every external symbol and
replaces warning/error callbacks with thread-local flags. No R API is called
by this component. No random-number code is included.

The main thread computes stirlerr(shape) and stirlerr(shape-1), preserving
the upstream arithmetic while avoiding a system lgamma/signgam data race.
Workers read those exact values through thread-local caches. Positive Gamma
inputs cannot reach reflection branches; an unexpected request returns a
failure flag and reruns the complete batch through R on the main thread.

In 0.2.5 the adapter also caches one finite dpois_raw value per worker/row.
The x/lambda bit patterns and log flag must match exactly. The entry is reset
at every row and shape initialization; a warning or nonfinite result prevents
storage. The upstream .inc arithmetic is unchanged.

Original bnpmccr sources retain their original MIT terms. This combined
distribution includes GPL-licensed Mathlib source, so DESCRIPTION declares
GPL (>= 2). LICENSE.original-MIT preserves the original copyright metadata.
The previous 0.2.3 distribution is unchanged.
