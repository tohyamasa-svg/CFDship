      do j=2,jmax-1
       do i=2,imax-1
c------------------------------------------
c  advection & viscous terms(Hyblid-scheme)
c------------------------------------------
          pex=dabs(re*(x(i+1,j)-x(i-1,j))*0.5*u2(i,j))
          pey=dabs(re*(y(i,j+1)-y(i,j-1))*0.5*v2(i,j))
          if (pex.lt.2.0d0) ax=0.0d0
          if (pex.ge.2.0d0) ax=1.0d0
          if (pey.lt.2.0d0) ay=0.0d0
          if (pey.ge.2.0d0) ay=1.0d0
c
          c1u=(dabs(u2(i,j))*( yn(i,j)-ye(i,j))
     .          +dabs(v2(i,j))*(-xn(i,j)+xe(i,j)))*ax*ya(i,j)
          c1v=(dabs(u2(i,j))*( yn(i,j)-ye(i,j))
     .          +dabs(v2(i,j))*(-xn(i,j)+xe(i,j)))*ay*ya(i,j)
          c2=-2.0d0*ya(i,j)**2*(alpha(i,j)+ganma(i,j))*(vis+ut(i,j))
          uem=(u(i+1,j  )-u(i-1,j  ))*0.5d0
          uep=(u(i+1,j  )+u(i-1,j  ))*0.5d0
          unm=(u(i  ,j+1)-u(i  ,j-1))*0.5d0
          unp=(u(i  ,j+1)+u(i  ,j-1))*0.5d0
          vem=(v(i+1,j  )-v(i-1,j  ))*0.5d0
          vep=(v(i+1,j  )+v(i-1,j  ))*0.5d0
          vnm=(v(i  ,j+1)-v(i  ,j-1))*0.5d0
          vnp=(v(i  ,j+1)+v(i  ,j-1))*0.5d0
          uen=(u(i+1,j+1)-u(i-1,j+1)-u(i+1,j-1)+u(i-1,j-1))*0.25d0
          ven=(v(i+1,j+1)-v(i-1,j+1)-v(i+1,j-1)+v(i-1,j-1))*0.25d0
          s1u=((u2(i,j)*uem-dabs(u2(i,j))*uep*ax)*yn(i,j)
     .          -(u2(i,j)*unm-dabs(u2(i,j))*unp*ax)*ye(i,j)
     .          -(v2(i,j)*uem-dabs(v2(i,j))*uep*ax)*xn(i,j)
     .          +(v2(i,j)*unm-dabs(v2(i,j))*unp*ax)*xe(i,j))*ya(i,j)
          s1v=((u2(i,j)*vem-dabs(u2(i,j))*vep*ay)*yn(i,j)
     .          -(u2(i,j)*vnm-dabs(u2(i,j))*vnp*ay)*ye(i,j)
     .          -(v2(i,j)*vem-dabs(v2(i,j))*vep*ay)*xn(i,j)
     .          +(v2(i,j)*vnm-dabs(v2(i,j))*vnp*ay)*xe(i,j))*ya(i,j)
          s2u=2.0d0*(alpha(i,j)*uep-beta(i,j)*uen+ganma(i,j)*unp)*ya(i,j)**2*(vis+ut(i,j))
     .         +(cof1(i,j)*(ye(i,j)*unm-yn(i,j)*uem)
     .         +cof2(i,j)*(xn(i,j)*uem-xe(i,j)*unm))*ya(i,j)**3*(vis+ut(i,j))
          s2v=2.0d0*(alpha(i,j)*vep-beta(i,j)*ven+ganma(i,j)*vnp)*ya(i,j)**2*(vis+ut(i,j))
     .         +(cof1(i,j)*(ye(i,j)*vnm-yn(i,j)*vem)
     .         +cof2(i,j)*(xn(i,j)*vem-xe(i,j)*vnm))*ya(i,j)**3*(vis+ut(i,j))
