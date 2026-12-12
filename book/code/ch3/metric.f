      do k=2,kmax-1
        do j=2,jmax-1
         do i=2,imax-1
          xe=(x(i+1,j,k)-x(i-1,j,k))*0.5d0
          ye=(y(i+1,j,k)-y(i-1,j,k))*0.5d0
          ze=(z(i+1,j,k)-z(i-1,j,k))*0.5d0
          xh=(x(i,j+1,k)-x(i,j-1,k))*0.5d0
          yh=(y(i,j+1,k)-y(i,j-1,k))*0.5d0
          zh=(z(i,j+1,k)-z(i,j-1,k))*0.5d0
          xs=(x(i,j,k+1)-x(i,j,k-1))*0.5d0
          ys=(y(i,j,k+1)-y(i,j,k-1))*0.5d0
          zs=(z(i,j,k+1)-z(i,j,k-1))*0.5d0
          ya=1./(xe*yh*zs+xh*ys*ze+xs*ye*zh-xe*ys*zh-xh*ye*zs-xs*yh*ze)
          ex(i,j,k)=(yh*zs-ys*zh)*ya
          hx(i,j,k)=(ys*ze-ye*zs)*ya
          sx(i,j,k)=(ye*zh-yh*ze)*ya
          ey(i,j,k)=(xs*zh-xh*zs)*ya
          hy(i,j,k)=(xe*zs-xs*ze)*ya
          sy(i,j,k)=(xh*ze-xe*zh)*ya
          ez(i,j,k)=(xh*ys-xs*yh)*ya
          hz(i,j,k)=(xs*ye-xe*ys)*ya
          sz(i,j,k)=(xe*yh-xh*ye)*ya
         enddo
        enddo
      enddo
