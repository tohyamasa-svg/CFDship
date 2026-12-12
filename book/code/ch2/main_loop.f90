! ---- 雛形: 実際のコードに差し替えること ----
do n = 1, nstep
  call set_velocity_bc(u, v, nx, ny)                 ! 壁面・流入・流出
  call calc_tilde_velocity(u, v, ut, vt, nx, ny, dx, dy, dt, nu)
  call calc_divergence(ut, vt, rhs, nx, ny, dx, dy)  ! rhs = div(u~)/dt
  rhs = rhs / dt
  call solve_poisson_sor(p, rhs, nx, ny, dx, dy, omega, tol, maxit)
  call correct_velocity(u, v, ut, vt, p, nx, ny, dx, dy, dt)
  if (mod(n, nout) == 0) call output(n, u, v, p)
end do
