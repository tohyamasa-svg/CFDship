! ---- 雛形: 実際のコードに差し替えること ----
! u の定義点 (i+1/2, j) における移流項・拡散項（1次風上 + 2次中心）
do j = 1, ny
  do i = 1, nx - 1
    vbar = 0.25d0 * (v(i,j-1) + v(i+1,j-1) + v(i,j) + v(i+1,j))
    if (u(i,j) >= 0.0d0) then
      dudx = (u(i,j) - u(i-1,j)) / dx
    else
      dudx = (u(i+1,j) - u(i,j)) / dx
    end if
    if (vbar >= 0.0d0) then
      dudy = (u(i,j) - u(i,j-1)) / dy
    else
      dudy = (u(i,j+1) - u(i,j)) / dy
    end if
    adv  = u(i,j) * dudx + vbar * dudy
    diff = (u(i+1,j) - 2.0d0*u(i,j) + u(i-1,j)) / dx**2 &
         + (u(i,j+1) - 2.0d0*u(i,j) + u(i,j-1)) / dy**2
    ut(i,j) = u(i,j) + dt * (-adv + nu * diff)
  end do
end do
