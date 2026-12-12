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
