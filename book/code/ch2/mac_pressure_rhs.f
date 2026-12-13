         resp=0.
         do j=2,jmax-1
          do i=2,imax-1
           ue=(u(i+1,j)-u(i-1,j))*0.5
           un=(u(i,j+1)-u(i,j-1))*0.5
           ve=(v(i+1,j)-v(i-1,j))*0.5
           vn=(v(i,j+1)-v(i,j-1))*0.5
           div=ddt*ya(i,j)*(yn(i,j)*ue-ye(i,j)*un-xn(i,j)*ve+xe(i,j)*vn)
           ux=ya(i,j)*( yn(i,j)*ue-ye(i,j)*un)
           uy=ya(i,j)*(-xn(i,j)*ue+xe(i,j)*un)
           vx=ya(i,j)*( yn(i,j)*ve-ye(i,j)*vn)
           vy=ya(i,j)*(-xn(i,j)*ve+xe(i,j)*vn)
           dp(i,j)=div-(ux**2+vy**2+2.0d0*vx*uy)
              if (resp.lt.abs(div*dt)) resp=abs(div*dt)
          enddo
         enddo
