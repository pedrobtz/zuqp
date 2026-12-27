# results print as they look

    Code
      qp_solve(H, -c(0.75, 1.25, -1), A = matrix(1, 1, 3), bl = 1, bu = 1, lower = 0)
    Output
      <zuqp_result> optimal (success)
        x           stocks = 0.25, bonds = 0.75, cash = 0
        value       -0.8125
        active      2 of 4 constraints
        iterations  2
    Code
      qp_solve(diag(2), c(1, 1), A = matrix(1, 1, 2), bl = 3, upper = 1)
    Output
      <zuqp_result> infeasible
        x           NA NA
        value       NA
        active      NA
        iterations  4
    Code
      qp_solve(NULL, c(1, 2), lower = 0, upper = 1)
    Output
      <zuqp_result> optimal (success)
        x            0 0
        value        0
        active       2 of 2 constraints
        iterations   3
        regularised  yes

