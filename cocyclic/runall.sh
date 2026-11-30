#!/bin/sh
# runall.sh -- the cocyclic structures of section 5 and 6, about an hour in all, most of it for autgroup.py.
# certorbits.py needs the file certified16.txt, written by certify16.py in the folder arithmetic.
# The symmetry groups aut*.npy and the subgroups R*.npy are large, and are removed at the end.
set -x
python3 groups16.py > groups16.log 2>&1
python3 autgroup.py had163.txt aut163.npy > autgroup163.log 2>&1
python3 cocyclic16.py had163.txt aut163.npy R163.npy > cocyclic163.log 2>&1
python3 cocycle.py had163.txt R163.npy cocycle163.json > cocycle163.log 2>&1
python3 d8form.py > d8form.log 2>&1
python3 twist16.py > twist16.log 2>&1
python3 reduce16.py > reduce16.log 2>&1
python3 cosetforms.py > cosetforms.log 2>&1
python3 certorbits.py > certorbits.log 2>&1
python3 menon16.py > menon16.log 2>&1
python3 autgroup.py w8.txt autw8.npy > autgroupw8.log 2>&1
python3 cocyclic16.py w8.txt autw8.npy Rw8.npy > cocyclicw8.log 2>&1
python3 cocycle.py w8.txt Rw8.npy cocyclew8.json > cocyclew8.log 2>&1
python3 twist.py w8.txt cocyclew8.json > twistw8.log 2>&1
python3 itoexample.py > itoexample.log 2>&1
python3 q8z8.py > q8z8.log 2>&1
for m in p12 had20_0 had20_1 had20_2; do
  python3 autgroup.py $m.txt aut_$m.npy > autgroup_$m.log 2>&1
  python3 cocyclicodd.py $m.txt aut_$m.npy R_$m.npy > cocyclic_$m.log 2>&1
  python3 cocycle.py $m.txt R_$m.npy cocycle_$m.json > cocycle_$m.log 2>&1
  python3 twist.py $m.txt cocycle_$m.json > twist_$m.log 2>&1
done
python3 reduce.py p12.txt cocycle_p12.json 4 > reduce_p12.log 2>&1
python3 p12orbits.py > p12orbits.log 2>&1
python3 p12twist.py > p12twist.log 2>&1
python3 fourthroots20.py > fourthroots20.log 2>&1
python3 cosetforms.py p12.txt cocycle_p12.json aut_p12.npy p12reps.txt > cosetforms_p12.log 2>&1
rm -f *.npy
