Experiment 7: literature review and proof attempt for the variance law of prime patterns.
Note: experiment7_variance_proof_attempt.md

Build:   gcc -O2 -march=native -o ssumf ssumf.c -lm ; gcc -O2 -march=native -o ssum3 ssum3.c -lm
Run:     python3 mkjobs.py ; sh -c "cat jobs.txt | xargs -P 2 -I{} sh -c '{}'"      (sieves to 2^30, outputs in out/)
         python3 analysis.py 30 0,2 0,4 0,6 0,10 0,30 0,2,6 0,6,12 0,2,6,8           (results_30.json)
         python3 make_tables.py --fig                                                 (tables.md, fig9_remainder.png)

ssumf.c    sieve for s_D(h) (mode s) and the cusp models (mode f); the version to use
ssum.c     first version. Mode s is fine; mode f loses precision for primes above 3e9. Kept because
           out/s_1073741824_0_2.txt and out/s_1073741824_0_6.txt came from it.
ssum3.c    as ssum.c with higher prefix moments, for the Cesaro-weight test (an3.py, t6.py)
cusp.py    residue polynomials Q_{h0}; cusp_cache.json holds the results
an.py      prefix sums -> F_D, model sums, R_D
review/    the referee's independent scripts
litcheck/  the independent calculation made during the literature search
out/       sieve outputs (prefix sums at 161 values of H, plus the first 256 values)
