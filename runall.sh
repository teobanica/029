#!/bin/sh
# runall.sh -- reruns the checks of the paper and writes one .log file next to each program.
# The long computations (butson8.c, bh88*.py, and the Mac jobs holloway, poirier, canelo, wanderlei)
# have their outputs already in the folder (butson8-q*.out, bh88*.log, macs/).  The cocyclic part, in the folder
# cocyclic, has its own runall.sh, called at the end.
set -x
cd bistochastic
for r in 3 4 6 8; do python3 p12search.py $r > p12search-mu$r.log 2>&1; done
python3 p12verify.py > p12verify.log 2>&1
python3 ditaforms.py > ditaforms.log 2>&1
python3 ditadivisor.py > ditadivisor.log 2>&1
for k in 0 1 2 3 4; do python3 exactcover16.py $k --first; done > exactcover16.log 2>&1
for k in 0 1 2 3 4; do python3 partitionmu8.py $k; done > partitionmu8.log 2>&1
for k in 2 3 4; do python3 mu6search16.py $k; done > mu6search16.log 2>&1
for k in 0 1 2 3 4; do python3 mu4search16.py 2 $k; done > mu2search16.log 2>&1
for k in 3 4; do for r in 3 4; do python3 mu4search16.py $r $k; done; done > mu4search16.log 2>&1
python3 forms16.py 3 > forms16.log 2>&1
python3 recognize16.py 3 > recognize16.log 2>&1
for n in 4 8 12 24; do python3 pairedsearch.py 3 $n; done > pairedsearch.log 2>&1
python3 partitionmu8.py 2 --mu4 > partitionmu4.log 2>&1
gcc -O3 -o bistomu8 bistomu8.c && for k in 2 3 4; do ./bistomu8 had16_$k.txt 2 -1; done > bistomu8.log 2>&1; rm -f bistomu8
cd ../butson
python3 aalto16cover.py bh162.txt > aalto16cover.log 2>&1
cd ../arithmetic
python3 twistforms.py > twistforms.log 2>&1
python3 butsontest.py > butsontest.log 2>&1
python3 certify16.py > certify16.log 2>&1
gcc -O3 -o mu4o20 mu4o20.c && for k in 0 1 2; do ./mu4o20 had20_$k.txt; done > mu4o20.log 2>&1; rm -f mu4o20 *.npy
cd ../symmetry
# autgroup.py takes about 6 minutes; orbits.py, conjorbits.py and autstructure.py need its output aut.npy
python3 autgroup.py had163.txt > autgroup.log 2>&1
python3 orbits.py > orbits.log 2>&1
python3 conjorbits.py > conjorbits.log 2>&1
python3 autstructure.py > autstructure.log 2>&1
rm -f aut.npy
cd ../cocyclic
sh runall.sh
cd ..
