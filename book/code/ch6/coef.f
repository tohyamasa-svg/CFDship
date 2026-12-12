       if (nmovg.ge.1) then
         areamv=area
         area=area0
         cpm=cpm+cphm
       endif
       area_inv=1.0d0/area
       cf=cfm*area_inv
c
       cp=cpm*area_inv
       cp=2.0d0*cp
       cpwl=2.0d0*cpwm*area_inv
       if (nmovg.ge.1) cpwl=2.0d0*cphm*area_inv
       if (nmovg.eq.9.or.nmovg.eq.10) cpwl=2.0d0*(cphm+cpwm)*area_inv
       cplid=2.0d0*cplm*area_inv
