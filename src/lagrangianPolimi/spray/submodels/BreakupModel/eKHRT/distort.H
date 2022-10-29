 scalar csubd = 5;
 scalar	 csubk =8;
 scalar cfocbck =1/12;
// tab_rtd is 1/t_d in TAB paper referenced in header
      scalar tab_rtd =   0.5 * csubd * mu /(rho * d*0.5* d*0.5);

      // tab_omsq is omega^2 in TAB paper referenced in header
 scalar tab_omsq = csubk * sigma /(rho * d*0.5 * d*0.5 * d*0.5) -tab_rtd * tab_rtd;


 	 if(tab_omsq <= 0.0)
      {
         y    = 0.0;
         yDot = 0.0;
      }
      else
      {
         scalar tab_om = sqrt(tab_omsq);
         scalar term1  = y - cfocbck * weLiquid;
         scalar term2  = (1.0 / tab_om) * (yDot + term1 * tab_rtd);

         // following is Eq. 4 in TAB paper referenced in header
         y =cfocbck * weLiquid + exp(-dt * tab_rtd) * (term1 * cos(tab_om * dt) + term2 * sin(tab_om * dt));

         yDot =            (cfocbck * weLiquid - y) * tab_rtd + Foam::exp(-dt * tab_rtd) * tab_om * (term2 * Foam::cos(tab_om * dt) - term1 * Foam::sin(tab_om * dt));

         y =min(1,max(y,0.0));
      }
