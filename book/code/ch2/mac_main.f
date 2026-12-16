      call input
      call grids
      do n=1,nmax
       call nsv
       call pressure
       if (mod(n,10).eq.0.and.num_turb.eq.1) call bl
      enddo
      call output
