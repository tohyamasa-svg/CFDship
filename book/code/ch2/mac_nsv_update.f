c-----------------
c  pressure terms
c-----------------
          pe=(p(i+1,j)-p(i-1,j))*0.5d0
          pn=(p(i,j+1)-p(i,j-1))*0.5d0
          px=ya(i,j)*( yn(i,j)*pe-ye(i,j)*pn)
          py=ya(i,j)*(-xn(i,j)*pe+xe(i,j)*pn)
c------------------------
c  Reynolds stress terms
c------------------------
          ue=(u(i+1,j)-u(i-1,j))*0.5d0
          un=(u(i,j+1)-u(i,j-1))*0.5d0
          ux=ya(i,j)*( yn(i,j)*ue-ye(i,j)*un)
          uy=ya(i,j)*(-xn(i,j)*ue+xe(i,j)*un)
          ve=(v(i+1,j)-v(i-1,j))*0.5d0
          vn=(v(i,j+1)-v(i,j-1))*0.5d0
          vx=ya(i,j)*( yn(i,j)*ve-ye(i,j)*vn)
          vy=ya(i,j)*(-xn(i,j)*ve+xe(i,j)*vn)
          ute=(ut(i+1,j)-ut(i-1,j))*0.5d0
          utn=(ut(i,j+1)-ut(i,j-1))*0.5d0
          utx=ya(i,j)*( yn(i,j)*ute-ye(i,j)*utn)
          uty=ya(i,j)*(-xn(i,j)*ute+xe(i,j)*utn)
          rex=utx*ux+uty*uy
          rey=utx*vx+uty*vy
          uex(i,j)=u2(i,j)+(-s1u-c1u*u2(i,j)+s2u+c2*u2(i,j)-px+rex)*dt
          vex(i,j)=v2(i,j)+(-s1v-c1v*v2(i,j)+s2v+c2*v2(i,j)-py+rey)*dt
       enddo
      enddo
      do j=2,jmax-1
       do i=2,imax-1
        u(i,j)=uex(i,j)
        v(i,j)=vex(i,j)
       enddo
      enddo
      call bound
