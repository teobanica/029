# Cocyclic Hadamard matrices in bistochastic form

**Teo B and Claude O**, November 2026

A complex Hadamard matrix is equivalent to a bistochastic matrix, by the Idel-Wolf theorem, but the proof of this fact is not constructive. We show that for a cocyclic Hadamard matrix, with cocycle &psi; over a group G, the problem reduces to the same problem for a unitary matrix of size [G : G<sub>0</sub>], the matrix of coset sums, for any subgroup G<sub>0</sub> on which &psi; is a coboundary over the unit circle. The main results are as follows:

- **Group-developed forms.** A cocyclic Hadamard matrix has a G-developed bistochastic form precisely when &psi; is a coboundary over the unit circle, which happens precisely when the group of values of &psi; meets the derived subgroup of the extension group trivially.
- **Reduction to coset sums.** The bistochastic forms whose column multipliers are, up to a fixed function, constant on the cosets of G<sub>0</sub> correspond to the unimodular solutions for the matrix of coset sums, and for the subgroups of index 2 they are explicit. In particular every cocyclic Hadamard matrix over a group having a cyclic subgroup of index 2 has explicit bistochastic forms, as for instance the matrices of Ito, over the dihedral groups.
- **The matrix had<sub>16.3</sub>.** The 2 real Hadamard matrices of order 16 having no real bistochastic form, had<sub>16.3</sub> and its transpose, are cocyclic only over the dihedral group D<sub>8</sub> of order 16, with extension group the generalized quaternion group of order 32, and their cocycle is a coboundary exactly on the cyclic subgroups. These subgroups explain 8 of the 10 orbits of bistochastic forms of had<sub>16.3</sub>, namely those having a nontrivial stabilizer, and the 2 remaining orbits come from no reduction. The orbits, stabilizers and reductions are certified, as well as the fact that none of the 225792 forms found is Butson, at any order.
- **Butson forms.** For matrices of order 2<sup>k</sup>, a Butson bistochastic form over the roots of unity of order 2<sup>t</sup>m can be replaced by one of order m, for suitable m, and had<sub>16.3</sub> has no such form over the roots of unity of order 2<sup>a</sup>3<sup>b</sup> or 2p<sup>b</sup>, with p &ge; 5 prime. Among the 1786763 classes of BH(16,4), exactly 1365626 are bistochastic over the 4-th roots of unity, and the other ones over no roots of unity of order 2<sup>a</sup>.
- **Small orders.** The Di&#355;&#259; products of matrices of the same order, or with a Fourier matrix of multiple order, have explicit forms. The real Hadamard matrices of order N &le; 20 all have explicit forms over the 24-th roots of unity, up to a common phase, except for had<sub>16.3</sub> and had<sub>16.4</sub>, whose explicit forms have entries in number fields of degree 16.

## Contents

- `029.pdf`, `029.tex`: the paper.
- `code029/`: the programs below, with their outputs, namely the `.log` files and the output folders of the laptop programs, and `runall.sh`, which reruns them. The programs are organized in the folders `bistochastic/`, `butson/`, `symmetry/`, `cocyclic/`, `arithmetic/`, and `macs/` for the laptop programs.
- The real Hadamard matrices of order 16 and 20 come from the catalogue of McKay, https://users.cecs.anu.edu.au/~bdm/data/hadamard.html, and are built, together with the other matrices, by `matrices.py`. The Butson matrices come from the catalogue of Lampio, &Ouml;sterg&aring;rd and Sz&ouml;ll&odblac;si, Zenodo record 2585766, from which the file `BH-16-4.txt` is to be downloaded for the laptop programs.

## Programs

| File | Content | Section |
|------|---------|---------|
| `matrices.py` | The matrices used in the paper, with their conventions | all |
| `bistochastic/ditaforms.py` | Bistochastic forms of the Di&#355;&#259; products of matrices of the same order | 1 |
| `bistochastic/ditadivisor.py` | Bistochastic forms of the Di&#355;&#259; products with a Fourier matrix of multiple order | 1 |
| `cocyclic/itoexample.py` | The Walsh matrix of order 8 over D<sub>4</sub>, with extension group Q<sub>16</sub>, and its twist | 3 |
| `bistochastic/mu4search16.py` | Real, and 3-rd and 4-th root, forms of the real matrices of order 16 | 4 |
| `bistochastic/exactcover16.py` | The exact cover test for the forms over the roots of unity of order 2<sup>a</sup> | 4 |
| `bistochastic/partitionmu8.py` | Forms over the 8-th roots of unity, via the cover decomposition | 4 |
| `bistochastic/bistomu8.c` | Exhaustive search of the forms over the 8-th roots of unity | 4 |
| `bistochastic/mu6search16.py` | Exhaustive search of the forms over the 6-th roots of unity | 4 |
| `bistochastic/forms16.py` | Numerical bistochastic forms, by the alternating iteration | 4 |
| `bistochastic/recognize16.py` | Isolation and phases of the numerical forms | 4 |
| `bistochastic/p12search.py` | Forms of the Paley matrix of order 12 over the roots of unity of order 3, 4, 6, 8 | 4 |
| `bistochastic/p12verify.py` | Check of the explicit form of the Paley matrix over the 6-th roots of unity | 4 |
| `bistochastic/pairedsearch.py` | The paired forms of had<sub>16.3</sub> | 5 |
| `butson/aalto16cover.py` | The exact cover test for the real classes of the Butson catalogue | 4 |
| `butson/butson8.c` | Bistochastic forms of the BH(8,q) classes, in exact cyclotomic arithmetic | 4 |
| `butson/ztab.py` | The cyclotomic tables used by `butson8.c` | 4 |
| `butson/bh88direct.py` | Direct search for the BH(8,8) classes | 4 |
| `butson/bh88cover.py` | Exact cover search for the BH(8,8) classes | 4 |
| `arithmetic/mu4o20.c` | Forms of the real matrices of order 20 over the 4-th roots of unity | 4 |
| `arithmetic/fam20.py` | The 1-parameter families of forms at order 20 | 4 |
| `arithmetic/order20.py` | Forms and degrees at order 20 | 4 |
| `symmetry/autgroup.py`, `cocyclic/autgroup.py` | The symmetry group of a real Hadamard matrix | 5, 6 |
| `symmetry/orbits.py` | The orbits of the 10 classes of forms of had<sub>16.3</sub> | 5 |
| `symmetry/conjorbits.py` | The orbits, without identifying the conjugate forms | 5 |
| `symmetry/autstructure.py` | The structure of the symmetry group of had<sub>16.3</sub> | 5 |
| `cocyclic/cocyclic16.py` | The centrally regular subgroups, at orders 8 and 16 | 5, 6 |
| `cocyclic/cocycle.py` | Explicit cocycles and extension groups, from the centrally regular subgroups | 5, 6 |
| `cocyclic/d8form.py` | The cocycle of had<sub>16.3</sub> over D<sub>8</sub>, its trivializations and coset sums | 5 |
| `cocyclic/groups16.py`, `cocyclic/groups.py` | Identification of the groups | 5, 6 |
| `cocyclic/twist16.py` | The twists of had<sub>16.3</sub> along the subgroups of index 2 | 5 |
| `cocyclic/reduce16.py` | The reductions of had<sub>16.3</sub> along the normal subgroups | 5 |
| `cocyclic/cosetforms.py` | Which forms come from a reduction, for all the subgroups, normal or not | 4, 5 |
| `cocyclic/certorbits.py` | Certified orbits, stabilizers and reductions for had<sub>16.3</sub> | 5 |
| `cocyclic/menon16.py` | The group-developed Hadamard matrices of order 16 | 5 |
| `cocyclic/cocyclicodd.py` | The centrally regular subgroups, at orders 12 and 20 | 6 |
| `cocyclic/q8z8.py` | No cocyclic Hadamard matrix of order 8 over Q<sub>8</sub> or Z<sub>8</sub> | 6 |
| `cocyclic/twist.py` | Group-developed forms and twists of a cocyclic matrix | 6 |
| `cocyclic/reduce.py` | The reductions to coset sums of a cocyclic matrix | 6 |
| `cocyclic/p12orbits.py` | The 2 orbits of forms of the Paley matrix over the 6-th roots of unity | 4 |
| `cocyclic/p12twist.py` | An explicit form of the Paley matrix over the 24-th roots of unity | 6 |
| `cocyclic/fourthroots20.py` | The forms at order 20 coming from the twists along Z<sub>10</sub> | 6 |
| `arithmetic/hpform.py` | High precision refinement of the forms | 7 |
| `arithmetic/lll.py` | The LLL algorithm, for minimal polynomials | 7 |
| `arithmetic/formdegree.py` | Algebraic degrees of the forms | 7 |
| `arithmetic/had163deg.py` | The degrees of the 10 classes of had<sub>16.3</sub> | 7 |
| `arithmetic/order8.py`, `arithmetic/rare8.py` | The degrees of the forms of the BH(8,4) classes | 7 |
| `arithmetic/butsontest.py` | First test of the roots of unity among the entries of the forms | 7 |
| `arithmetic/certify16.py` | Krawczyk certificates, and exclusion of the roots of unity at all orders | 7 |
| `arithmetic/twistforms.py` | The classes 8 and 9 of had<sub>16.3</sub>, in exact arithmetic | 7 |

## Laptop programs

| File | Content | Output |
|------|---------|--------|
| `macs/poirier.py` | Random search of the bistochastic forms of had<sub>16.3</sub> | `macs/poirier-out/` |
| `macs/formclasses.py` | Sorting of the forms found by `poirier.py` into the 10 classes | `macs/poirier-out/formclasses.txt` |
| `macs/wanderlei/wanderlei.py` | Second search, aimed at small basins of attraction | `macs/wanderlei/wanderlei-out/` |
| `macs/holloway.c`, `macs/holloway.py` | The classes of BH(16,4) bistochastic over the 4-th roots of unity | `macs/holloway-out/` |
| `macs/canelo/canelo.c` | Exact cover check for the other classes of BH(16,4) | `macs/canelo/` |

## Running the code

The programs need Python 3 with numpy, and a C compiler. The command `sh runall.sh`, run in `code029/`, reruns all the programs except for the laptop ones, in about an hour and a half, most of it for the symmetry groups, the large intermediate files being removed at the end. Each laptop program runs on its own, printing its progress and writing its results in its output folder, `holloway.c` and `canelo.c` needing the file `BH-16-4.txt` from the Butson catalogue.
