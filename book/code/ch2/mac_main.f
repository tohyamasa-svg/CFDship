      implicit real*8 (a-h,o-z)
      common /ita/n,nmax,numrst
      common /box/imax,jmax,dt,vis,pi,uconst,ddt,ri3,r6,pr
      common /turb1/num_turb,num_intg
      common /sor/reli,acp,acu,acv,act
c
      print *,'[file.grd] check...'
      call input
      call grids
      print *,'OK!'
      do n=1,nmax
       call nsv
       call pressure
       if (mod(n,10).eq.0.and.num_turb.eq.1) call bl
      enddo
      call output
      stop
      end
