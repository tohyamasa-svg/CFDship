c 11-water-line
         elseif (numbd(l,1).eq.11) then
          u(i,j,k)=u(i,j,k+1)
          v(i,j,k)=v(i,j,k+1)
          w(i,j,k)=w(i,j,k+1)
          if (nsfv.ge.1.and.k+2.le.kmax) then
           d12=dsqrt((x(i,j,k+1)-x(i,j,k))**2+(y(i,j,k+1)-y(i,j,k))**2
      1      +(z(i,j,k+1)-z(i,j,k))**2)
           d23=dsqrt((x(i,j,k+2)-x(i,j,k+1))**2+(y(i,j,k+2)-y(i,j,k+1))**2
      1      +(z(i,j,k+2)-z(i,j,k+1))**2)
           if (d23.gt.1.0d-12) then
            r96=d12/d23
            if (nmovg.eq.10) r96=r96*wsec(i)
            u(i,j,k)=u(i,j,k+1)+(u(i,j,k+1)-u(i,j,k+2))*r96
            v(i,j,k)=v(i,j,k+1)+(v(i,j,k+1)-v(i,j,k+2))*r96
            w(i,j,k)=w(i,j,k+1)+(w(i,j,k+1)-w(i,j,k+2))*r96
            if (lim96.ge.1.and.k+3.le.kmax) then
             d34=dsqrt((x(i,j,k+3)-x(i,j,k+2))**2
      1         +(y(i,j,k+3)-y(i,j,k+2))**2+(z(i,j,k+3)-z(i,j,k+2))**2)
             if (d34.gt.1.0d-12) then
              r97=d23/d34
              u(i,j,k)=u(i,j,k+1)+r96*xmm96(u(i,j,k+1)-u(i,j,k+2),
      1          (u(i,j,k+2)-u(i,j,k+3))*r97)
              v(i,j,k)=v(i,j,k+1)+r96*xmm96(v(i,j,k+1)-v(i,j,k+2),
      1          (v(i,j,k+2)-v(i,j,k+3))*r97)
              w(i,j,k)=w(i,j,k+1)+r96*xmm96(w(i,j,k+1)-w(i,j,k+2),
      1          (w(i,j,k+2)-w(i,j,k+3))*r97)
             endif
            endif
           endif
          endif
