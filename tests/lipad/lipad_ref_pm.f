c
c     Extracted from LIPAD (swift_lipadBC.f: fill_mbin_pm, lines 7341-7392;
c     getpo_pm, lines 7395-7490; getar_pm, lines 10046-10083) unchanged apart
c     from line endings and the names (ref_ prefix). ref_pm_set does what the
c     end of LIPAD's grid_init (lines 7493-7546) does once the grid and the
c     Green's function have been read from their file, which here are given as
c     arguments instead. LIPAD, the Lagrangian Integrator for Planetary
c     Accretion and Dynamics by Harold F. Levison, Martin J. Duncan, and
c     Edward Thommes (Levison, Duncan & Thommes 2012, AJ 144, 119), is
c     distributed under the GNU General Public License version 3. Used only as
c     a reference by verify_lipad_kernels.f90; it is not part of the Swiftest
c     library.
c
      subroutine ref_fill_mbin_pm(sign,mass,u,mbpm,iuml,iumu)

      include 'swift.inc'
      include 'COL.v2.inc'
      include 'PM.inc'
      include 'MASSX.v2.inc'

      integer id,i,iu,iul,iuu,iuml,iumu
      real*8 sign,mass,mbpm(NBINU)
      real*8 u,delul,fm,fx

c---

      iu = int((u-uin)/du) + 1

      if( (iu.gt.0) .and. (iu.le.nbinuu) ) then

         if(u.le.ucent(iu)) then
            iul = iu-1
            iuu = iu
            delul = (u-ucent(iu-1)) / (ucent(iu)-ucent(iu-1))
         else
            iul = iu
            iuu = iu+1
            delul = (u-ucent(iu)) / (ucent(iu+1)-ucent(iu))
         endif

         if( (delul.gt.0.6) .or. (iul.lt.1) ) then
            fm = 1.0d0
         else if( (delul.lt.0.4) .or. (iuu.gt.nbinuu) ) then
            fm = 0.0d0
         else
            fx = (delul-0.4)/0.2
            fm = 3.0d0*(fx**2) - 2.0d0*(fx**3)
         endif

c         write(71,*) delu,fm

         if(iuu.le.nbinuu) then
            mbpm(iuu) = mbpm(iuu) + sign*scale(iuu)*mass*fm
         endif
         if(iul.ge.1) then
            mbpm(iul) = mbpm(iul) + sign*scale(iul)*mass*(1.0d0-fm)
         endif

         iumu = max(iumu,iuu)
         iuml = min(iuml,iul)

      endif

      return
      end

c---------------------------------------------------------------------
      subroutine ref_getpo_pm(u,mbpm,iuml,iumu,potip)

      include 'swift.inc'
      include 'COL.v2.inc'
      include 'PM.inc'

      real*8 xh,yh,potip
      real*8 pot(-1:NBINU+2)
      real*8 poi,u,delu,mbpm(NBINU)
      integer iu,iu1,iu2,l,lp,iuml,iumu
      integer ll1,ll2

      real*8 ai0,ai1,ai2,ai3
      real*8 hi0,hi1,delu2,delu3,bias,tension,delul
      real*8 yi0,yi1,yi2,yi3

c      save pot               !  This is not commented out in original version 

c-----
c...  Executable code      

      iu = int((u-uin)/du) + 1
      if( (iu.lt.1) .or. (iu.gt.nbinuu) ) then
         potip = 0.0d0
         return                 !  <========= NOTE!!!!
      endif
      
      if(u.le.ucent(iu)) then
         iu1 = iu-2
         iu2 = iu+1
         delu = (u-ucent(iu-1)) / (ucent(iu)-ucent(iu-1))
      else
         iu1 = iu-1
         iu2 = iu+2
         delu = (u-ucent(iu)) / (ucent(iu+1)-ucent(iu))
      endif

c...  Do the convolution.  Only do what is needed
      ll1 = max(1,iu1) 
      ll2 = min(nbinuu,iu2) 
      do l = ll1 , ll2 
         pot(l) = 0.0d0
         
         do lp = max(1,iuml) , min(nbinuu,iumu)
            pot(l) = pot(l) + green(l,lp)*mbpm(lp)
         enddo
         pot(l) = pot(l)*sqrpoi(l)
         
cvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
c     write(79,*) l,ucent(l),pot(l)
c^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
      enddo
      
c...  This is bad and should be fixed
c      pot(0) = pot(1)
c      pot(-1) = pot(1)
c      pot(nbinuu+1) = pot(nbinuu)
c      pot(nbinuu+2) = pot(nbinuu)
      pot(ll1-1) = pot(ll1)
      pot(ll1-2) = pot(ll1)
      pot(ll2+1) = pot(ll2)
      pot(ll2+2) = pot(ll2)

c...  Now interpolate
      bias = 0.0d0
      tension = 0.0d0

      delu2 = delu * delu
      delu3 = delu2 * delu
      
      yi0 = pot(iu1)
      yi1 = pot(iu1+1)
      yi2 = pot(iu1+2)
      yi3 = pot(iu1+3)

      hi0  = (yi1-yi0)*(1.0+bias)*(1.0-tension)/2.0d0
      hi0  = hi0 + (yi2-yi1)*(1.0-bias)*(1.0-tension)/2.0d0
      hi1  = (yi2-yi1)*(1+bias)*(1.0-tension)/2.0d0
      hi1  = hi1 + (yi3-yi2)*(1.0-bias)*(1.0-tension)/2.0d0

      ai0 =  2.0d0*delu3 - 3.0d0*delu2 + 1.0d0
      ai1 =    delu3 - 2.0d0*delu2 + delu
      ai2 =    delu3 -   delu2
      ai3 = -2.0d0*delu3 + 3.0d0*delu2

      potip = ai0*yi1 + ai1*hi0 + ai2*hi1 + ai3*yi2

cvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
c      posq = (xh(ip)-xcm)**2 + (yh(ip)-ycm)**2
c      u = 0.5d0 * log(posq)
c      write(78,*) iu0,u,potip
c      write(76,*) u,ucent(iu0),delu
c^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

      return
      end

c---------------------------------------------------------------------
      subroutine ref_getar_pm(xb,yb,iuml,iumu,mbpm,ar)

      include 'swift.inc'
      include 'COL.v2.inc'
      include 'PM.inc'
      include 'PM2.inc'

      integer nbod,nbodm,iuml,iumu,iflg
      real*8 mass(NTPMAX),po1,po2,poi
      real*8 xbl,ybl,mbpm(NBINU),dt
      real*8 xb,yb
      
      integer i
      real*8 pot1,pot2,ar,ui(NTPMAX),u

c---
      poi = sqrt(xb**2 + yb**2)

      if( (poi.lt.po(1)) .or. (poi.gt.po(nbinuu)) ) then
         ar = 0.0d0
      else
         xbl = xb/DELTAPO
         ybl = yb/DELTAPO
         po1 = sqrt(xbl**2+ybl**2)
         u = log(po1)
         call ref_getpo_pm(u,mbpm,iuml,iumu,pot1)

         xbl = xb*DELTAPO
         ybl = yb*DELTAPO
         po2 = sqrt(xbl**2+ybl**2)
         u = log(po2)
         call ref_getpo_pm(u,mbpm,iuml,iumu,pot2)

         ar = -1.0d0*(pot2-pot1) / (po2-po1) 
      endif

      return
      end

c---------------------------------------------------------------------
c     Sets the PM grid and Green's function as grid_init does after
c     reading them (from grid_init, swift_lipadBC.f lines 7509-7545)
      subroutine ref_pm_set(uin0,du0,n,ucent0,greenin)

      include 'swift.inc'
      include 'COL.v2.inc'
      include 'PM.inc'

      integer n,i,j
      real*8 uin0,du0,ucent0(n),greenin(n,n)
      real*8 u1,po1,u2,po2

      uin = uin0
      du = du0
      nbinuu = n
      uout = uin + du*nbinuu
      do j=1,nbinuu
         do i=1,nbinuu
            green(i,j) = greenin(i,j)
         enddo
      enddo

      do i=1,nbinuu
         ucent(i) = ucent0(i)
         po(i) = exp(ucent(i))
         sqrpoi(i) = 1.0d0/sqrt(po(i))
         
         u1 = uin + du*float(i-1)
         po1 = exp(u1)
         
         u2 = uin + du*float(i)
         po2 = exp(u2)
         
         scale(i) = 2.0d0 * (po(i)**1.5) * (u2-u1) / (po2**2-po1**2)
      enddo

      ucent(0) = 2.0d0*ucent(1) - ucent(2)
      ucent(nbinuu+1) = 2.0d0*ucent(nbinuu) - ucent(nbinuu-1)

      return
      end
