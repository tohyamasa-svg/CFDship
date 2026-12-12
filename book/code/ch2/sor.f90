! ---- 雛形: 実際のコードに差し替えること ----
subroutine solve_poisson_sor(p, rhs, nx, ny, dx, dy, omega, tol, maxit)
  implicit none
  integer, intent(in)    :: nx, ny, maxit
  real(8), intent(inout) :: p(0:nx+1, 0:ny+1)
  real(8), intent(in)    :: rhs(nx, ny), dx, dy, omega, tol
  real(8) :: cx, cy, cc, pnew, err, pnorm
  integer :: i, j, it

  cx = 1.0d0 / dx**2
  cy = 1.0d0 / dy**2
  cc = 1.0d0 / (2.0d0 * (cx + cy))

  do it = 1, maxit
    err = 0.0d0;  pnorm = 0.0d0
    do j = 1, ny
      do i = 1, nx
        pnew = cc * ( cx * (p(i+1,j) + p(i-1,j)) &
                    + cy * (p(i,j+1) + p(i,j-1)) - rhs(i,j) )
        pnew = (1.0d0 - omega) * p(i,j) + omega * pnew
        err   = err   + (pnew - p(i,j))**2
        pnorm = pnorm + pnew**2
        p(i,j) = pnew
      end do
    end do
    call set_pressure_bc(p, nx, ny)          ! dp/dn = 0 など
    if (sqrt(err / max(pnorm, 1.0d-30)) < tol) exit
  end do
end subroutine solve_poisson_sor
