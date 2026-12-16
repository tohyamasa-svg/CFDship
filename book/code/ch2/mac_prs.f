      DO 10 K = 2,KM
      DO 10 J = 2,JM
        CC = .5/(C1(J,K)+C3(J,K))
        PA = C1(J,K)*(P(J+1,K)+P(J-1,K))+C3(J,K)*(P(J,K+1)+P(J,K-1))
     1      +.25*C2(J,K)*(P(J+1,K+1)-P(J-1,K+1)-P(J+1,K-1)+P(J-1,K-1))
     2      +.5*C4(J,K)*(P(J+1,K)-P(J-1,K))
     3      +.5*C5(J,K)*(P(J,K+1)-P(J,K-1))
        PP = (PA-Q(J,K))*CC
        ERR = ERR+(PP-P(J,K))**2
        P(J,K) = P(J,K)*(1.-CONST)+PP*CONST
   10 CONTINUE
