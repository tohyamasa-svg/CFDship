        do j=1,jmax
         hm=h(i,max(j,jr(i)),1)*ramp
         if (nmovg.eq.5.or.nmovg.eq.6) then
          s=min(1.0d0,gw(i,j,1)/0.005d0)
          phi=s*s*(3.0d0-2.0d0*s)
          hm=((1.0d0-phi)*h(i,1,1)+phi*h(i,max(j,jr(i)),1))*ramp
         endif
         if (nmovg.eq.9.or.nmovg.eq.10) hm=hm*wsec(i)
         dep=z0(i,j,kd)-z0(i,j,1)
         do k=1,kd
          f=(z0(i,j,kd)-z0(i,j,k))/dep
          if (nmovg.eq.8) then
           if (hm.ge.0.0d0) then
            f=0.0d0
            if (k.eq.1) f=1.0d0
           else
            f=max(0.0d0,1.0d0-(z0(i,j,k)-z0(i,j,1))/(-2.0d0*hm))
           endif
          endif
          g=max(0.0d0,1.0d0-gw(i,j,k)/dgk(k))
          x(i,j,k)=x0(i,j,k)+g*dxw(k)
          y(i,j,k)=y0(i,j,k)+g*dyw(k)
          z(i,j,k)=z0(i,j,k)-hm*f
         enddo
        enddo
