      double precision function slope(a,b)
c**********************************************************c
      implicit real*8 (a-h,o-z)
      if (a*b.le.0.0d0) then
       slope=0.0d0
      else
       slope=2.0d0*a*b/(a+b)
      endif
      return
      end
c**********************************************************c
      double precision function tvdc(fm2,fm1,f0,fp1,fp2,c)
c**********************************************************c
      implicit real*8 (a-h,o-z)
      if (c.ge.0.0d0) then
       tvdc= 0.5d0*(slope(fp1-f0,f0-fm1)-slope(f0-fm1,fm1-fm2))
      else
       tvdc=-0.5d0*(slope(fp1-f0,fp2-fp1)-slope(f0-fm1,fp1-f0))
      endif
      return
      end
c
