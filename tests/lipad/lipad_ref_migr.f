c
c     Extracted from LIPAD (swift_lipadBC.f, lines 10861-11306) unchanged apart from
c     line endings (CRLF to LF): LIPAD, the Lagrangian Integrator for Planetary
c     Accretion and Dynamics by
c     Harold F. Levison, Martin J. Duncan, and Edward Thommes
c     (Levison, Duncan & Thommes 2012, AJ 144, 119), distributed under the
c     GNU General Public License version 3. Used only as a reference by
c     verify_lipad_kernels.f90; it is not part of the Swiftest library.
c     The routines are those LIPAD uses to find the encounters of a sub-embryo
c     with single planetesimals for its migration: migr_ovrlap, migr_lifetime,
c     migr_get_den, and migr_get_4v_solns.
c

C
C
C***********************************************************************
C
C
      SUBROUTINE migr_ovrlap(ipl,a,e,lovrlap)

      include 'swift.inc'
      include 'MIGR.inc'
C
      logical lovrlap
      integer ipl
      real*8 Rmin,Rmax,a,e,Dinflnce,Perih,Apph
C
      Rmin=a*(1.D0-e)               !particle perihelion
      Rmax=a*(1.D0+e)               !particle aphelion
C
      lovrlap=.false.
      Dinflnce=a0(ipl)*(Pmass(ipl)/3.d0)**third

c      Perih=a0(ipl)*(1.D0-e0(ipl))  !planet perihelion
c      Apph =a0(ipl)*(1.D0+e0(ipl)) !planet aphelion
      Perih=a0(ipl)    ! later we assume circular orbit
      Apph =a0(ipl)

      if((Rmin.le.Apph).and.(Rmax.ge.Perih)) then
         lovrlap = .true.
      else if( (a.gt.a0(ipl)) .and. ! START of HFL changes
     &        ((Rmin-Apph) .lt. ArnldK*Dinflnce/1.1) ) then ! Note the 1.1
         lovrlap = .true.
      else if( (a.lt.a0(ipl)) .and.
     &        ((Perih-Rmax) .lt. ArnldK*Dinflnce/1.1) ) then ! Note the 1.1
         lovrlap = .true.
      endif

      return
      end
C
C
c-------------------------------------------------------------------
C
C
      SUBROUTINE migr_lifetime(a,e,inc,Nenctr,ruse,Prob,xret,yret,zret,
     &     vxret,vyret,vzret)
C
      include 'swift.inc'
      include 'MIGR.inc'

      integer NTRY,NTRYA
c      parameter(NTRY=30)
      parameter(NTRY=20)
      parameter(NTRYA=4*NTRY)

      logical lbad
      integer ic,iv,Nenctr,icd,iret,itry,ict,i
      real*8 mpl,apl,rpl,vc,ruse,tani,cosi,rh,bpomin,bpomax
      real*8 vx4(4),vy4(4),vz4(4),a,e,inc,Prob
      real*8 bpoave,bzmax,phimin,phimax,cthetamin,cross,fluxavg
      real*8 phi,poh,cpsi,yh,xh,zh,den,xr,yr,zr,rr,vxr,vyr,vzr
      real*8 vdotr,vr(4),cphi,por,rannum

      real*8 xk(NTRYA),yk(NTRYA),zk(NTRYA),vxk(NTRYA),vyk(NTRYA)
      real*8 flux(NTRYA),vzk(NTRYA),sumf(0:NTRYA)
      real*8 xret,yret,zret,vxret,vyret,vzret

      real*8 grnd_MT

c----
c...  Executable code 
c      write(*,*) 'Here #L0'


      apl=a0(Nenctr)                     !planet semimajor axis, a0
      rpl=Pradius(Nenctr)    !Planet's radius
      mpl=Pmass(Nenctr)       !Planet's mass
      vc =  sqrt(1.0d0/apl)

c..   get limits and calculate cross section
      tani = tan(inc)
      cosi = cos(inc)
c      bpomin = a*(1.0-e) - apl
      bpomin = a*(1.0-e)*cosi - apl
      if( bpomin .lt. (-1.0d0*ruse)) then
         bpomin = -1.0d0*ruse
      endif
      bpomax = a*(1.0+e) - apl
      if( bpomax .gt. ruse) then
         bpomax = ruse
      endif
      bpoave = (bpomax+bpomin)/2.0d0
      bzmax = abs((bpoave+apl)*tani)
      if( bzmax .gt. ruse) then
         bzmax = ruse
      endif

c      write(*,*) 'Here #L5'
c...  get crossection on a sphere
      cphi = (bpomax**2 + (2.0d0*apl*bpomax) - ruse**2)/
     &     (2.0d0*apl*ruse)
c      write(*,*) 'Here #L6',cphi
      if(cphi.gt.1.0d0) then
         if(cphi.gt.1.000001d0) then
            write(*,*) 'Warning #6.0: cphi = ',cphi
            write(*,*) '              ',a,e
            write(*,*) '              ',inc,mpl
            write(*,*) '              ',apl,ruse
            write(*,*) '              ',bpomax,bpomin
         endif
         cphi = 1.0d0
      else if(cphi.lt.-1.0d0) then
         if(cphi.lt.-1.000001d0) then
            write(*,*) 'Warning #6.1: cphi = ',cphi
            write(*,*) '              ',a,e
            write(*,*) '              ',inc,mpl
            write(*,*) '              ',apl,ruse
            write(*,*) '              ',bpomax,bpomin
cvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
c            write(*,*) 'Here #L10 ',bpomax,apl,ruse
c            stop
c^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
         endif
         cphi = -1.0d0
      endif
      phimin = acos(cphi)

      cphi = (bpomin**2 + (2.0d0*apl*bpomin) - ruse**2)/
     &     (2.0d0*apl*ruse)
      if(cphi.gt.1.0d0) then
         if(cphi.gt.1.000001d0) then
            write(*,*) 'Warning #6.2: cphi = ',cphi
         endif
         cphi = 1.0d0
      else if(cphi.lt.-1.0d0) then
         if(cphi.lt.-1.000001d0) then
            write(*,*) 'Warning #6.3: cphi = ',cphi
         endif
         cphi = -1.0d0
      endif
      phimax = acos(cphi)

      cthetamin = bzmax/ruse
c      write(*,*) 'Here #L8'

      cross = 4.0d0 * (ruse**2) * cthetamin * (phimax-phimin)

c...  get density and velocity at corners and middle

      ic = 0
      ict = 0

      do itry=1,NTRY

         phi = phimin + grnd_MT() * (phimax-phimin)
         if(grnd_MT().lt.0.5d0) then
            phi = -1.0d0 * phi
         endif

         zh = bzmax * (2.0d0*grnd_MT() - 1.0d0 )

c         por = sqrt(ruse**2 - zh**2)
c         poh = sqrt( apl**2 + por**2 + 2.0d0*apl*por*cos(phi) )
c         spsi = por*sin(phi)/poh
c         yh = poh*spsi
c         xh = sqrt(poh**2-yh**2)

         rh = sqrt( apl**2 + ruse**2 + 2.0d0*apl*ruse*cos(phi) )
         poh = sqrt(rh**2-zh**2)
         cpsi = (poh**2 + apl**2 - ruse**2 + zh**2)/(2.0d0*poh*apl)
         if(cpsi.gt.1.0d0) then
c            write(*,*) 'Warning cpsi = ',cpsi, ' > 1 !'
            cpsi = 1.0d0
         endif
         if(cpsi.lt.-1.0d0) then
c            write(*,*) 'Warning cpsi = ',cpsi, ' < -1 !'
            cpsi = -1.0d0
         endif

         xh = poh*cpsi
         yh = sqrt(poh**2-xh**2)
         if(phi.lt.0.0d0) yh = -1.0d0 * yh


         call migr_get_den(a,e,inc,poh,zh,den)
         if(den.ne.0.0) then
            iret = 0
            call migr_get_4v_solns(a,e,inc,xh,yh,zh,vx4,vy4,vz4,
     &           iret,lbad)
            if(.not.lbad) then
               ic = ic + 1
               xr = xh - apl
               yr = yh
               zr = zh
               rr = sqrt(xr**2 + yr**2 + zr**2)
               do iv=1,4
                  vxr = vx4(iv)
                  vyr = vy4(iv) - vc
                  vzr = vz4(iv)
                  vdotr = xr*vxr + yr*vyr + zr*vzr
                  vr(iv) = vdotr/rr
                  if(vdotr.lt.0.0d0) then
                     ict = ict + 1
                     xk(ict) = xh
                     yk(ict) = yh
                     zk(ict) = zh
                     vxk(ict) = vx4(iv)
                     vyk(ict) = vy4(iv)
                     vzk(ict) = vz4(iv)
                     flux(ict) = -1.0d0*den*vr(iv)/4.0d0

                  endif
               enddo
            endif
         endif
      enddo

      fluxavg = 0.0d0
      do i=1,ict
         fluxavg = fluxavg + flux(i)
      enddo

      if( (ic.ne.0) .and. (fluxavg.gt.0.0d0) ) then

c         prob = (fluxavg/float(ic))  * cross !  units 1/grok
         prob = (fluxavg/float(NTRY))  * cross !  units 1/grok

      else

         prob = 0.0d0
         return            ! < ======= NOTE !!!!!!

      endif

c      write(*,*) 'Here #L80',ict
c...  choose which xv
      if(ict.eq.0) then
         write(*,*) 'Error #22'
         call util_exit(1)                   ! <==========  NOTE !!!!
      endif

      sumf(0) = 0.0d0
      sumf(1) = flux(1)
      do i=2,ict
         sumf(i) = sumf(i-1) + flux(i)
      enddo
      rannum = grnd_MT()*sumf(ict)
      itry = -1
      do i=1,ict
        if( (rannum.gt.sumf(i-1)) .and. (rannum.le.sumf(i))) then
           itry = i
           exit
        endif
      enddo

      xret = xk(itry)
      yret = yk(itry)
      zret = zk(itry)
      vxret = vxk(itry)
      vyret = vyk(itry)
      vzret = vzk(itry)

      return
      end

c-------------------------------------------------------------------
C
C
      SUBROUTINE migr_get_den(a,e,inc,pou,zu,den)

c I am using Equation 1 of Nesvorny et al. 2004, AJ, 127, 1768.


      include 'swift.inc'
      include 'MIGR.inc'

      real*8 a,e,inc,pou,zu,den,r2,r,cos2b,p1,p2,p2a,p3

c----

      r2 = pou**2 + zu**2
      r = sqrt(r2)
      cos2b = pou**2 / r2         

      p1 = 2.0d0 * (PI**3) * (a**2) * r

      p2a = r/a - 1.0d0
      p2 = e*e - p2a**2

      p3 = cos2b - cos(inc)**2 

      if((p2.gt.0.0) .and. (p3.gt.0.0)) then

         den = 1.0d0 / (p1 * sqrt(p2*p3) )

      else

         den = 0.0d0

      endif

      return
      end

c---------------------------------------------------------------------
c-----------------------------------------------------------------------
c                      GET_4V_SOLNS.F
c-----------------------------------------------------------------------   
c
c Given orbital elements aei and a point (xyz), this routine returns 
c the 4 velocity trajectories for intersections between the 4 orbits 
c and the point.

c Assumes GMSUN = 1

c Input:  x,y,z,rc,poc2   ==> location of point (real*8)
c         gmsum,a,e,hz2,h2   ==> tracer elements (real*8)
c
c Output: vx(4),vy(4),vz(4)  ==> encounter velocity vectors (real*8)
c
c Author:  CA 5/26/2005
c Last Hacked:
c-----------------------------------------------------------------------
      subroutine migr_get_4v_solns(a,e,inc,xc,yc,zc,vx,vy,vz,iret,lbad)

      include 'swift.inc'

c inputs
      integer iret
      real*8 a,e,inc, poc
      real*8 xc,yc,zc,rc,poc2

c internals
      real*8 v2,cosu,rv,hz2,h2,hz
      real*8 b,c,d

c output
      real*8 vx(4),vy(4),vz(4)
      logical lbad

cvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
c     my stuff
c      real*8  vphit,vrt,vzt,sinu
c^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^


c.. begin executable


c...  Angular momentum and its components
      h2 = a*( 1.0d0 - e*e ) 
      hz2 = h2 * (cos(inc)**2)
      hz = sqrt(hz2)


c...  get geometry
      poc2 = xc**2 + yc**2
      poc = sqrt(poc2)
      rc = sqrt(poc2 + zc**2)

c      if( (rc.lt.(a*(1.-e))) .or.
c     &     (rc.gt.(a*(1.+e))) )  then
c         write(*,*) 'Warning 1: ',(a*(1.-e)),rc,(a*(1.+e)) 
c         lbad=.true.
c         return   !  <=====  NOTE !!!!!!!
c      endif

c      if(abs(zc).gt.(poc*tan(inc))) then
c         write(*,*) 'Warning 2: ',abs(zc),(poc*tan(inc)) 
c         lbad=.true.
c         return   !  <=====  NOTE !!!!!!!
c      endif

c...  compute temp variables                                                 
      v2 = ( 2.0d0*a - rc ) / ( a*rc )                                        

      cosu = (1.0d0 - rc/a) / e         ! eccentric anomomly  I think
      if(cosu .lt. -1.0d0) then
         write(*,*) 'Warning #7.1 ',iret,cosu
         if(iret.ne.0) then
            lbad=.true.
            return              !  <=====  NOTE !!!!!!!
         else
            cosu = -1.0d0       !  I should not have to do this!!!!!!!
         endif
      endif
      if(cosu .gt.  1.0d0) then
         write(*,*) 'Warning #7.2 ',iret,cosu
         if(iret.ne.0) then
            lbad=.true.
            return              !  <=====  NOTE !!!!!!!
         else
            cosu = 1.0d0       !  I should not have to do this!!!!!!!
         endif
      endif

      rv = e*sqrt(a*(1.0d0-cosu*cosu))  ! r * v_r I think

      b = -2.0d0*zc*rv
      c = zc*zc*v2 + hz2 - h2
c...                               I should not have to do this!!!!!!!
      if( (b*b - 4.0d0*c*rc*rc) .lt. -1.0d11) then !  Note constant
         write(*,*) 'Warning #8 ',(b*b - 4.0d0*c*rc*rc)
         lbad=.true.
         return                 !  <=====  NOTE !!!!!!!
      else if( (b*b - 4.0d0*c*rc*rc) .lt. 0.0d0) then
         d = 0.0d0
      else
         d = sqrt(b*b - 4.0d0*c*rc*rc)
      endif

c...  compute the 4 velocity solutions 

c... 1st velo -------                                        
      vz(1) = (-b + d) / (2.0*rc*rc)
      vx(1) = ( xc*(rv - zc*vz(1)) - yc*hz )/poc2
      vy(1) = ( yc*(rv - zc*vz(1)) + xc*hz )/poc2

c...  2nd velo -------                                     
      vz(2) = (-b - d) / (2.0*rc*rc)
      vx(2) = ( xc*(rv - zc*vz(2)) - yc*hz )/poc2
      vy(2) = ( yc*(rv - zc*vz(2)) + xc*hz )/poc2

c... 3th velo -------                                            
      vz(3) = (b + d) / (2.0*rc*rc)
      vx(3) = ( xc*(-rv - zc*vz(3)) - yc*hz )/poc2
      vy(3) = ( yc*(-rv - zc*vz(3)) + xc*hz )/poc2

c...  4th velo -------                        
      vz(4) = (b - d) / (2.0*rc*rc)
      vx(4) = ( xc*(-rv - zc*vz(4)) - yc*hz )/poc2
      vy(4) = ( yc*(-rv - zc*vz(4)) + xc*hz )/poc2

cvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
c      write(*,*) 'Here #G99 ',(b*b - 4.0*c*rc*rc)
c      write(*,*) 'Here #G100',vx,vy,vz
c      if( (poc.lt.(a*(1.-e))) .or.
c     &     (poc.gt.(a*(1.+e))) ) stop
c
c      if( (b*b - 4.0*c*rc*rc) .lt. 0.0d0) stop
c^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

      lbad=.false.

      return
      end           ! end of get_4v_solns.f
c-----------------------------------------------------------------------
