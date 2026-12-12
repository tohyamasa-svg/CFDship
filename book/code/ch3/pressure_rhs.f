           ue=(u(i+1,j,k)-u(i-1,j,k))*0.5d0
           uh=(u(i,j+1,k)-u(i,j-1,k))*0.5d0
           us=(u(i,j,k+1)-u(i,j,k-1))*0.5d0
           ve=(v(i+1,j,k)-v(i-1,j,k))*0.5d0
           vh=(v(i,j+1,k)-v(i,j-1,k))*0.5d0
           vs=(v(i,j,k+1)-v(i,j,k-1))*0.5d0
           we=(w(i+1,j,k)-w(i-1,j,k))*0.5d0
           wh=(w(i,j+1,k)-w(i,j-1,k))*0.5d0
           ws=(w(i,j,k+1)-w(i,j,k-1))*0.5d0
           div=(ex(i,j,k)*ue+hx(i,j,k)*uh+sx(i,j,k)*us)
      1        +(ey(i,j,k)*ve+hy(i,j,k)*vh+sy(i,j,k)*vs)
      2        +(ez(i,j,k)*we+hz(i,j,k)*wh+sz(i,j,k)*ws)
           dp(i,j,k)=div*ddt
          enddo
         enddo
        enddo
         do k=2,kmax-1
          do j=2,jmax-1
           do i=2,imax-1
            pem=(p(i+1,j,k)-p(i-1,j,k))*0.5d0
            phm=(p(i,j+1,k)-p(i,j-1,k))*0.5d0
            psm=(p(i,j,k+1)-p(i,j,k-1))*0.5d0
            pep=(p(i+1,j,k)+p(i-1,j,k))*0.5d0
            php=(p(i,j+1,k)+p(i,j-1,k))*0.5d0
            psp=(p(i,j,k+1)+p(i,j,k-1))*0.5d0
            peh=(p(i+1,j+1,k)-p(i+1,j-1,k)
      1           -p(i-1,j+1,k)+p(i-1,j-1,k))*0.25d0
            phs=(p(i,j+1,k+1)-p(i,j+1,k-1)
      1           -p(i,j-1,k+1)+p(i,j-1,k-1))*0.25d0
            pse=(p(i+1,j,k+1)-p(i+1,j,k-1)
      1           -p(i-1,j,k+1)+p(i-1,j,k-1))*0.25d0
            dp(i,j,k)=dp(i,j,k)
      1        -2.0d0*(alp1(i,j,k)+alp2(i,j,k)+alp3(i,j,k))*p(i,j,k)
      2        +2.0d0*(alp1(i,j,k)*pep+alp2(i,j,k)*php+alp3(i,j,k)*psp
      3               +bet1(i,j,k)*peh+bet2(i,j,k)*phs+bet3(i,j,k)*pse)
      4               +gam1(i,j,k)*pem+gam2(i,j,k)*phm+gam3(i,j,k)*psm
            p0=p(i,j,k)
            if (i.ge.3.and.i.le.imax-2) dp(i,j,k)=dp(i,j,k)+crc*alp1(i,j,k)
      1        *(0.25d0*(p(i+2,j,k)-2.0d0*p0+p(i-2,j,k))
      2             -(p(i+1,j,k)-2.0d0*p0+p(i-1,j,k)))
           if (j.ge.3.and.j.le.jmax-2) dp(i,j,k)=dp(i,j,k)+crc*alp2(i,j,k)
      1       *(0.25d0*(p(i,j+2,k)-2.0d0*p0+p(i,j-2,k))
      2            -(p(i,j+1,k)-2.0d0*p0+p(i,j-1,k)))
           if (k.ge.3.and.k.le.kmax-2) dp(i,j,k)=dp(i,j,k)+crc*alp3(i,j,k)
      1       *(0.25d0*(p(i,j,k+2)-2.0d0*p0+p(i,j,k-2))
      2            -(p(i,j,k+1)-2.0d0*p0+p(i,j,k-1)))
