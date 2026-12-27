! Writes a decoded CUTEst problem as the data of a quadratic program.
!
! Run from a directory holding OUTSDIF.d and the compiled ELFUN, GROUP,
! RANGE and EXTER of one problem (tools/maros-meszaros/make-fixture does
! this). It writes, to standard output, what CUTEst evaluates at x = 0 and at
! a second point, x1:
!
!   f(0), the gradient g(0), the Hessian H (of the objective; the Lagrangian's
!   with y = 0), the variables' bounds, and, when there are constraints, c(0),
!   the Jacobian J, their bounds and which rows are equalities and linear;
!   then f(x1) and c(x1).
!
! fixture.R reads it, checks that f(x1) = f(0) + g'x1 + x1'H x1 / 2 and
! c(x1) = c(0) + J x1, which holds only for a quadratic objective and linear
! constraints, and writes the problem as zuqp takes it.
!
! Every section is a header line, `name count`, followed by `count` values,
! one per line, matrices by column.
PROGRAM extract
  IMPLICIT NONE
  INTEGER, PARAMETER :: wp = KIND(1.0D0)
  INTEGER, PARAMETER :: input = 55, out = 6, io_buffer = 11
  INTEGER :: status, n, m, i
  REAL(KIND = wp) :: f
  REAL(KIND = wp), ALLOCATABLE :: X(:), X1(:), XL(:), XU(:), Y(:), CL(:), CU(:)
  REAL(KIND = wp), ALLOCATABLE :: G(:), H(:, :), C(:), J(:, :)
  LOGICAL, ALLOCATABLE :: EQUATN(:), LINEAR(:)

  OPEN(input, FILE = 'OUTSDIF.d', FORM = 'FORMATTED', STATUS = 'OLD')
  REWIND input
  CALL CUTEST_cdimen(status, input, n, m)
  CALL check(status, 'cdimen')

  ALLOCATE(X(n), X1(n), XL(n), XU(n), G(n), H(n, n))
  IF (m > 0) THEN
    ALLOCATE(Y(m), CL(m), CU(m), C(m), J(m, n), EQUATN(m), LINEAR(m))
    CALL CUTEST_csetup(status, input, out, io_buffer, n, m, X, XL, XU, Y, &
                       CL, CU, EQUATN, LINEAR, 0, 0, 0)
  ELSE
    CALL CUTEST_usetup(status, input, out, io_buffer, n, X, XL, XU)
  END IF
  CALL check(status, 'setup')

  ! The second point: away from 0 in every coordinate, and not symmetric.
  DO i = 1, n
    X1(i) = 0.5_wp + REAL(MOD(7 * i, 11), wp) / 10.0_wp
  END DO
  X = 0.0_wp

  WRITE(out, '(A, 2(1X, I0))') 'dims', n, m
  IF (m > 0) THEN
    CALL CUTEST_cofg(status, n, X, f, G, .TRUE.)
    CALL check(status, 'cofg')
    Y = 0.0_wp
    CALL CUTEST_cdh(status, n, m, X, Y, n, H)
    CALL check(status, 'cdh')
  ELSE
    CALL CUTEST_ufn(status, n, X, f)
    CALL check(status, 'ufn')
    CALL CUTEST_ugr(status, n, X, G)
    CALL check(status, 'ugr')
    CALL CUTEST_udh(status, n, X, n, H)
    CALL check(status, 'udh')
  END IF
  CALL section('f0', [f])
  CALL section('g', G)
  CALL section('H', RESHAPE(H, [n * n]))
  CALL section('xl', XL)
  CALL section('xu', XU)

  IF (m > 0) THEN
    CALL CUTEST_ccfg(status, n, m, X, C, .FALSE., m, n, J, .TRUE.)
    CALL check(status, 'ccfg')
    CALL section('c0', C)
    CALL section('J', RESHAPE(J, [m * n]))
    CALL section('cl', CL)
    CALL section('cu', CU)
    CALL section('equality', MERGE(1.0_wp, 0.0_wp, EQUATN))
    CALL section('linear', MERGE(1.0_wp, 0.0_wp, LINEAR))
    CALL CUTEST_cfn(status, n, m, X1, f, C)
    CALL check(status, 'cfn')
    CALL section('f1', [f])
    CALL section('c1', C)
    CALL CUTEST_cterminate(status)
  ELSE
    CALL CUTEST_ufn(status, n, X1, f)
    CALL check(status, 'ufn')
    CALL section('f1', [f])
    CALL CUTEST_uterminate(status)
  END IF
  CALL section('x1', X1)
  CLOSE(input)

CONTAINS

  SUBROUTINE section(name, values)
    CHARACTER(LEN = *), INTENT(IN) :: name
    REAL(KIND = wp), INTENT(IN) :: values(:)
    INTEGER :: k
    WRITE(out, '(A, 1X, I0)') name, SIZE(values)
    DO k = 1, SIZE(values)
      WRITE(out, '(ES25.17)') values(k)
    END DO
  END SUBROUTINE section

  SUBROUTINE check(code, what)
    INTEGER, INTENT(IN) :: code
    CHARACTER(LEN = *), INTENT(IN) :: what
    IF (code /= 0) THEN
      WRITE(0, '(A, A, A, I0)') 'CUTEst ', what, ' failed with status ', code
      STOP 1
    END IF
  END SUBROUTINE check

END PROGRAM extract
