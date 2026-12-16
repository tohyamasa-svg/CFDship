      DO 10 N = 1,NSTEPS
         CALL RHS
         ERR = 0.
         DO 20 I=1,ISTEP0
            CALL PRS
            CALL PRSBC
            IF(ERR.LT.EPS) GO TO 30
   20    CONTINUE
   30    WRITE(*,*) N ,ERR
         CALL NS
         CALL BC
