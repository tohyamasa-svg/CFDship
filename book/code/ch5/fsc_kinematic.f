c advection terms(1st-order upwind + MUSCL-TVD correction)
c--------------------------------------
           hem=0.5d0*(h(i+1,j,k)-h(i-1,j,k))
           hhm=0.5d0*(h(i,j+1,k)-h(i,j-1,k))
           hep=0.5d0*(h(i+1,j,k)+h(i-1,j,k))
           hhp=0.5d0*(h(i,j+1,k)+h(i,j-1,k))
           heh=(h(i+1,j+1,k)-h(i+1,j-1,k)-h(i-1,j+1,k)+h(i-1,j-1,k))*0.25d0
c
           h_a1=dabs(hucon(i,j))
      1         +dabs(hvcon(i,j))
           h_b1=hucon(i,j)*hem-dabs(hucon(i,j))*hep
      1       +hvcon(i,j)*hhm-dabs(hvcon(i,j))*hhp
           if (nup1d.eq.0) then
             if (i.ge.3.and.i.le.imax-2) h_b1=h_b1+hucon(i,j)*tvdc(
      1        h(i-2,j,k),h(i-1,j,k),h(i,j,k),h(i+1,j,k),h(i+2,j,k),
      2        hucon(i,j))
             if (j.ge.3.and.j.le.jmax-2) h_b1=h_b1+hvcon(i,j)*tvdc(
      1        h(i,j-2,k),h(i,j-1,k),h(i,j,k),h(i,j+1,k),h(i,j+2,k),
      2        hvcon(i,j))
           endif
           h_b1=h_b1+wfs(i,j)
           dmp=0.0d0
           if (ndamp.gt.0.and.j.gt.jd) dmp=cdamp*(dble(j-jd)/dble(ndamp))**2
           if (ndampi.gt.0.and.i.gt.id) dmp=max(dmp,
      1       cdamp*(dble(i-id)/dble(ndampi))**2)
c--------------------------------------
           hden=1.+(h_a1+dmp)*dt
           sph=(hold(i,j)-h_b1*dt)/hden-h(i,j,k)
c--------------------------------------
c           if (resph.lt.dabs(h(i,j,k))) resph=dabs(h(i,j,k))
c
           h(i,j,k)=h(i,j,k)+acf*sph
