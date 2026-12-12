          ymax=ydis(jmax-1)
          do j=2,jmax-1
            if (inw.eq.1) then
             fy=ydis(j)*dabs(vol(j))*(1.0d0-dexp(-yp(j)/apls))
            endif
c            if (.not.(ip.ge.i.and.is.le.i.and.kp.ge.k.and.ks.le.k)) then
            if (inw.eq.0) then
             fy=ydis(j)*dabs(vol(j))
            endif
            if (fmax.lt.fy) then
             fmax=fy
             ymax=ydis(j)
            endif
          enddo
c
          infrag=1
          do j=2,jmax-1
c--Set Fwake--
            fwake=min(ymax*fmax,cwk*ymax*udif**2/fmax)
c--Set utout--
            fkleb=1.0d0/(1.0d0+5.5d0*(ckleb*ydis(j)/ymax)**6)
            utout=acof*ccp*fwake*fkleb
c--Set utin--
            blendl=ckarman*ydis(j)*(1.0d0-dexp(-yp(j)/apls))
            utin=blendl**2*dabs(vol(j))
c--Set Y_crossover--
            if (utin .le.utout .and.infrag.eq.1) ut(i,j,k)=utin
            if (utout.le.utin .and.infrag.eq.1) infrag=0
            if (infrag.eq.0) ut(i,j,k)=utout
          enddo
