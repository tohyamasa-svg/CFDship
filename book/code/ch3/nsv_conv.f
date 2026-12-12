            uem=0.5d0*(u(i+1,j,k)-u(i-1,j,k))
            uhm=0.5d0*(u(i,j+1,k)-u(i,j-1,k))
            usm=0.5d0*(u(i,j,k+1)-u(i,j,k-1))
            uep=0.5d0*(u(i+1,j,k)+u(i-1,j,k))
            uhp=0.5d0*(u(i,j+1,k)+u(i,j-1,k))
            usp=0.5d0*(u(i,j,k+1)+u(i,j,k-1))
            ueh=(u(i+1,j+1,k)-u(i+1,j-1,k)-u(i-1,j+1,k)+u(i-1,j-1,k))*0.25d0
            uhs=(u(i,j+1,k+1)-u(i,j+1,k-1)-u(i,j-1,k+1)+u(i,j-1,k-1))*0.25d0
            use=(u(i+1,j,k+1)-u(i+1,j,k-1)-u(i-1,j,k+1)+u(i-1,j,k-1))*0.25d0
c--------------------------------------
c advection terms(1st-order upwind + MUSCL-TVD correction)
c--------------------------------------
            u_a1=dabs(ucon(i,j,k))
      1         +dabs(vcon(i,j,k))
      2         +dabs(wcon(i,j,k))
            u_b1=ucon(i,j,k)*uem-dabs(ucon(i,j,k))*uep
      1       +vcon(i,j,k)*uhm-dabs(vcon(i,j,k))*uhp
      2       +wcon(i,j,k)*usm-dabs(wcon(i,j,k))*usp
           if (li.eq.1) u_b1=u_b1+ucon(i,j,k)*tvdc(u(i-2,j,k),
      1      u(i-1,j,k),u(i,j,k),u(i+1,j,k),u(i+2,j,k),ucon(i,j,k))
           if (lj.eq.1) u_b1=u_b1+vcon(i,j,k)*tvdc(u(i,j-2,k),
      1      u(i,j-1,k),u(i,j,k),u(i,j+1,k),u(i,j+2,k),vcon(i,j,k))
           if (lk.eq.1) u_b1=u_b1+wcon(i,j,k)*tvdc(u(i,j,k-2),
      1      u(i,j,k-1),u(i,j,k),u(i,j,k+1),u(i,j,k+2),wcon(i,j,k))
c-------------------------------
c viscous terms
c-------------------------------
           u_b2=
      1         2.0d0*(alp1(i,j,k)*uep+alp2(i,j,k)*uhp+alp3(i,j,k)*usp
      2               +bet1(i,j,k)*ueh+bet2(i,j,k)*uhs+bet3(i,j,k)*use)
      3               +gam1(i,j,k)*uem+gam2(i,j,k)*uhm+gam3(i,j,k)*usm
           u_a2=-2.0d0*(alp1(i,j,k)+alp2(i,j,k)+alp3(i,j,k))
