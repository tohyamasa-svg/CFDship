      do n=1,nmax
        nn=1
        if (nmax >= 1000) nn=nmax/1000
        if (mod(n,nn).eq.0) call resistance
        call nsv
        if (num_fs.eq.1) call fsc
        if (nmovg.eq.1.or.nmovg.eq.3.or.nmovg.eq.4.or.nmovg.eq.5.or.
      1     nmovg.eq.6.or.nmovg.eq.7.or.nmovg.eq.8.or.nmovg.eq.9.or.
      3     nmovg.eq.10.or.
      2     (nmovg.eq.2.and.n.eq.1)) then
         call movegrid
         call metric
        endif
        call pressure
        if (mod(n,10).eq.0.and.num_turb.eq.1) call bl
        if (mod(n,ndiag).eq.0) then
         call divcheck
         hmx=-1.0d30
         hmn= 1.0d30
         do j=1,jmax
          do i=1,imax
           hmx=max(hmx,h(i,j,1))
           hmn=min(hmn,h(i,j,1))
          enddo
         enddo
         write(21,'(i7,f9.3,9es13.4)') n,n*dt,resmom,resmax,respois,
      1         divrms,cf,cp,cf+cp,hmx,hmn
         call flush(21)
         if (resmom.ne.resmom) then
          print *,'NaN detected. stop at n=',n
          exit
         endif
        endif
      enddo
