c
c     Extracted from LIPAD (swift_lipadBC.f, lines 10095-10217) unchanged apart from
c     line endings (CRLF to LF): LIPAD, the Lagrangian Integrator for Planetary
c     Accretion and Dynamics by
c     Harold F. Levison, Martin J. Duncan, and Edward Thommes
c     (Levison, Duncan & Thommes 2012, AJ 144, 119), distributed under the
c     GNU General Public License version 3. Used only as a reference by
c     verify_lipad_kernels.f90; it is not part of the Swiftest library.
c
      subroutine focusing_factor(m1,r1,m2,r2,a1,vcoll,msun,fg)
      include 'swift.inc'
c     input
      real*8 m1,r1,m2,r2,a1,vcoll,msun
c     output
      real*8 fg  ! gravitational focussing
c     internals
      real*8 vesc,rHill,d,v2k,F2B,sin2i,ri
      real*8 q,rlF2B,rlFG,rlF2B_liss,F2B_liss
      real*8 LogF25,LogF50,d4,d2,ratio,Vhill,beta
      external LogF25,LogF50

c     compute the mutual escape velocity 
cvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
c      if( (r1+r2).eq.0.0d0) then
c         write(*,*) 'Here #GF1',m1,m2,r1,r2
c      endif
c^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
      vesc=sqrt(2.d0*(m1+m2)/(r1+r2))

c     compute mutual Hill radius (in cm)
      rHill=a1*((m1+m2)/msun/3.d0)**(1./3.)

      v2k=(msun/a1) ! square of kepler velocity 

c     stuff to correct for gaussian velocity speed. (see WS93)
      vhill=vcoll/sqrt(v2k)/(rHill/a1)
      if(vhill.ge.2)then
         beta=2.7
      elseif(vhill.lt.1.)then
         beta=1.0
      else
         beta=1.+(vhill-1)*1.7
      endif

cvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
c      beta = 1.0
c^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

c     compute normalized sum or radii (in Rhill)
      d=(r1+r2)/rHill

c     compute the two body gravitational focussing
      F2B=(1.d0+beta*vesc**2/vcoll**2)

c     compute the effective relative inclination for Lissauer's formulae
c     i_H in greenzweig and Lissauer 1990, which stands for the relative
c     velocity assuming e_H=2i_H

      sin2i=(vcoll**2/v2k)*4.d0/7.d0 ! using formula A1 in Kenyon and Luu 98
      ri=a1*sqrt(sin2i)/rHill  ! i_H in greenzweig and Lissauer 1990

      q=2.2*d/ri**2
      rlF2B=log10(F2B)
      F2B_liss=1.+1.80178/d/ri**2
      rlF2B_liss=log10(F2B_liss)
      if(ri.le..25)then
         rlFg=LogF25(ri,d)/rlF2B_liss*rlF2B
      elseif(ri.le.0.5)then
         d4=d*(4.*ri)**(-2)
         d2=d*(2.*ri)**(-2)
         rlFg=(2.-4*ri)*LogF25(.25d0,d4)+(4.*ri-1.)*LogF50(.5d0,d2)
         rlFg=rlFg/rlF2B_liss*rlF2B
      elseif(ri.le.2.5)then
         rlFg=LogF50(ri,d)/rlF2B_liss*rlF2B
      else
         rlFg=rlF2B
      endif

      fg=10.d0**rlFg

      return
      end

c------------
c     auxiliary functions for gravitational focussing calculation
      real*8 function LogF25(ri,d)

      include 'swift.inc'
      real*8 ri,d,q,rlFg

      q=2.2*d/ri**2
      if(ri.le..25.and.q.le..4)then
         rlFg=.725-log10(d)-log10(ri)
      elseif(ri.le..25.and.q.le.1.)then
         rlFg=.96-.685*log10(d)-1.63*log10(ri)
      elseif(ri.le..25.and.q.le.6.3)then
         rlFg=1.195-(1.375+0.219*ri)*log10(q)-3.*log10(ri)
      elseif(ri.le..25.and.q.gt.6.3)then
         rlFg=.78-.175*ri-1.5*log10(d)
      else
         write(*,*)'ERROR #19 - in LogF25: i too big',ri,d,q
         call util_exit(1)
      endif

      LogF25=rlFg
      return
      end

c------------
      real*8 function LogF50(ri,d)

      include 'swift.inc'
      real*8 ri,d,q,f2B,rlF2B,rlFg

      q=2.2*d/ri**2
      F2B=1.+1.80178/d/ri**2
      rlF2B=log10(F2B)
      if(ri.le.2.5)then
         rlFg=rlF2B+(.0971+.0794*log10(ri))*(ri-2.5)**2
         if(log10(d).gt.ri-3)then
            rlFg=rlFg-0.0216*(3.-ri+log10(d))*(ri-2.5)**2
         endif
      else
         write(*,*)'ERROR #20 - in LogF50: i too big',ri,d,q
         call util_exit(1)
      endif
      LogF50=rlFg
      return
      end


c---------------------------------------------------------------------
