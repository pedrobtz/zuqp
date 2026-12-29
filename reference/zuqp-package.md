# zuqp: Dense Quadratic Programming with the 'DAQP' Solver

Solves small dense convex quadratic programs, with bounds, two-sided
linear constraints, equalities, positive semidefinite Hessians (and so
linear programs) and binary constraints, through 'DAQP'
<https://github.com/darnstrom/daqp>, Daniel Arnström's dual active-set
solver in plain C, described in Arnström et al. (2022)
[doi:10.1109/TAC.2022.3176430](https://doi.org/10.1109/TAC.2022.3176430)
. Models keep the solver's workspace between calls, so sequences of
nearby problems are solved warm. A front end takes the arguments of
solve.QP() from 'quadprog' and returns its result, so moving from
'quadprog' is a rename.

## See also

Useful links:

- <https://pedrobtz.github.io/zuqp/>

- <https://github.com/pedrobtz/zuqp>

- Report bugs at <https://github.com/pedrobtz/zuqp/issues>

## Author

**Maintainer**: Pedro Baltazar <pedrobtz@gmail.com> \[copyright holder\]

Authors:

- Pedro Baltazar <pedrobtz@gmail.com> \[copyright holder\]

Other contributors:

- Daniel Arnström (Author of DAQP, the bundled C code in
  src/vendor/daqp) \[contributor, copyright holder\]

- DAQP contributors (See inst/COPYRIGHTS) \[contributor\]

- Nick Gould (CUTEst SIF files behind a test fixture, see
  inst/COPYRIGHTS) \[copyright holder\]

- Dominique Orban (CUTEst SIF files behind a test fixture) \[copyright
  holder\]

- Philippe Toint (CUTEst SIF files behind a test fixture) \[copyright
  holder\]
