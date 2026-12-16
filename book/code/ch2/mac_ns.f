      DO 10 K = 2,KM
      DO 10 J = 2,JM
C***  conservative form
        UNL = XX(J,K)*(U(J+1,K)**2-U(J-1,K)**2)*.5
     1       +YX(J,K)*(U(J,K+1)**2-U(J,K-1)**2)*.5
     2       +XY(J,K)*(U(J+1,K)*V(J+1,K)-U(J-1,K)*V(J-1,K))*.5
     3       +YY(J,K)*(U(J,K+1)*V(J,K+1)-U(J,K-1)*V(J,K-1))*.5
        VNL = XX(J,K)*(U(J+1,K)*V(J+1,K)-U(J-1,K)*V(J-1,K))*.5
     1       +YX(J,K)*(U(J,K+1)*V(J,K+1)-U(J,K-1)*V(J,K-1))*.5
     2       +XY(J,K)*(V(J+1,K)**2-V(J-1,K)**2)*.5
     3       +YY(J,K)*(V(J,K+1)**2-V(J,K-1)**2)*.5
        UVS = C1(J,K)*(U(J+1,K)-2.*U(J,K)+U(J-1,K))
     1       +C2(J,K)*(U(J+1,K+1)-U(J+1,K-1)-U(J-1,K+1)+U(J-1,K-1))*.25
     2       +C3(J,K)*(U(J,K+1)-2.*U(J,K)+U(J,K-1))+.5*C4(J,K)
     3       *(U(J+1,K)-U(J-1,K))+.5*C5(J,K)*(U(J,K+1)-U(J,K-1))
        VVS = C1(J,K)*(V(J+1,K)-2.*V(J,K)+V(J-1,K))
     1       +C2(J,K)*(V(J+1,K+1)-V(J+1,K-1)-V(J-1,K+1)+V(J-1,K-1))*.25
     2       +C3(J,K)*(V(J,K+1)-2.*V(J,K)+V(J,K-1))+.5*C4(J,K)
     3       *(V(J+1,K)-V(J-1,K))+.5*C5(J,K)*(V(J,K+1)-V(J,K-1))
C
        D(J,K) = U(J,K)+DT*(-UNL-.5*XX(J,K)*(P(J+1,K)-P(J-1,K))
     1          -.5*YX(J,K)*(P(J,K+1)-P(J,K-1))+REI*UVS)
        Q(J,K) = V(J,K)+DT*(-VNL-.5*XY(J,K)*(P(J+1,K)-P(J-1,K))
     1          -.5*YY(J,K)*(P(J,K+1)-P(J,K-1))+REI*VVS)
   10 CONTINUE
