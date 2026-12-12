c
c     Stand-ins for the LIPAD and Swift support routines and common blocks that the
c     reference routines in lipad_ref_*.f call: a scriptable uniform deviate in
c     place of LIPAD's Mersenne Twister, and setters for the gas disk common block.
c
      subroutine util_exit(i)
      integer i
      write(*,*) 'util_exit called', i
      stop 1
      end
c     Scripted / random uniform generator replacing LIPAD's Mersenne Twister
      real*8 function grnd_MT()
      real*8 uscript
      integer lscript
      common/c_script/uscript,lscript
      real*8 useq(1000)
      integer iseq
      common/c_seq/useq,iseq
      real*8 r
      if(lscript.eq.1) then
         grnd_MT = uscript
      else if(lscript.eq.2) then
         iseq = iseq + 1
         grnd_MT = useq(iseq)
      else
         call random_number(r)
         grnd_MT = r
      endif
      return
      end
      subroutine set_script(u,l)
      real*8 u,uscript
      integer l,lscript
      common/c_script/uscript,lscript
      uscript = u
      lscript = l
      return
      end
c     Scripts a sequence of n deviates (lscript = 2)
      subroutine set_seq(u,n)
      integer n,i
      real*8 u(n)
      real*8 useq(1000)
      integer iseq
      common/c_seq/useq,iseq
      real*8 uscript
      integer lscript
      common/c_script/uscript,lscript
      do i=1,n
         useq(i) = u(i)
      enddo
      iseq = 0
      lscript = 2
      return
      end
c     Number of scripted deviates drawn so far
      integer function get_nseq()
      real*8 useq(1000)
      integer iseq
      common/c_seq/useq,iseq
      get_nseq = iseq
      return
      end
c     Sets sub-embryo 1 of LIPAD's migration common blocks (MIGR.inc)
      subroutine set_migr(apl,pmassi,pradi,arnldki)
      include 'swift.inc'
      include 'MIGR.inc'
      real*8 apl,pmassi,pradi,arnldki
      a0(1) = apl
      e0(1) = 0.0d0
      i0(1) = 0.0d0
      Pmass(1) = pmassi
      Pradius(1) = pradi
      Nplanets = 1
      third = 1.0d0/3.0d0
      ArnldK = arnldki
      return
      end
      subroutine set_dust(zs,fl)
      real*8 zs,fl
      real*8 deng0s,gpower,zscale1,rgi,rgf,tgdecay
      real*8 deng0,dcometcgs,dcomet,flarpow
      real*8 tglinear0,dtglinear
      common/c_dust/deng0s,gpower,zscale1,rgi,rgf,tgdecay,
     &    deng0,dcometcgs,dcomet,flarpow,tglinear0,dtglinear
      zscale1 = zs
      flarpow = fl
      return
      end
c     Sets the whole gas disk common block
      subroutine set_gas(dg0,gp,zs,fl,ri,rf,td,tl0,dtl,dc)
      real*8 dg0,gp,zs,fl,ri,rf,td,tl0,dtl,dc
      real*8 deng0s,gpower,zscale1,rgi,rgf,tgdecay
      real*8 deng0,dcometcgs,dcomet,flarpow
      real*8 tglinear0,dtglinear
      common/c_dust/deng0s,gpower,zscale1,rgi,rgf,tgdecay,
     &    deng0,dcometcgs,dcomet,flarpow,tglinear0,dtglinear
      deng0 = dg0
      gpower = gp
      zscale1 = zs
      flarpow = fl
      rgi = ri
      rgf = rf
      tgdecay = td
      tglinear0 = tl0
      dtglinear = dtl
      dcometcgs = dc
      return
      end
c     No gaps in the gas disk
      logical function gaps_test(id,po)
      integer id
      real*8 po
      gaps_test = .false.
      return
      end
      real*8 function gaps_replu(id,po)
      integer id
      real*8 po
      gaps_replu = 1.0d0
      return
      end
