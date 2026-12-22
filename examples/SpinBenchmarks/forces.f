c Compare the three force kernels with no orbital stepping.
c Supply the same heliocentric state in au and days for all.
c Links swiftest_yarkovsky_getacch_pl_all: build Swiftest at commit 3e448d8c or
c earlier (see YARKOVSKY.md).
      program forces
      use swiftest, only: sw_force=>swiftest_yarkovsky_getacch_pl_all
      include 'swift.inc'
      include 'yarko/const.inc'
      include 'yarko/spin.inc'
      include 'yarko/yarko.inc'
      include 'filter/filter.inc'
      include 'filter/cb_oscel.inc'
      integer istat(NTPMAX,NSTAT),i,j,ns,ios
      real*8 m(NPLMAX),p(NPLMAX),x(NTPMAX,3),ir(NTPMAX)
      real*8 f(NTPMAX,3),saved(3),t,vel(3,1),acc(3,1)
      real*8 linear(3,1)
      real*8 ctmp(7),stmp(7),rot(3,1),rs,ms,gm,lum,th
      common /times/ t
      istat=0
      is_forward=.true.
      use_yarko=.true.
      t0=0.d0
      t=0.d0
      m=0.d0
      p=0.d0
      rho_surf(1)=1500.d0
      C_th(1)=680.d0
      lum=3.828d26
      do
         read(*,*,iostat=ios) ns,m(1),R(1),K_th(1),omega(1),
     :         s(:,1),osc_elmts(1:5,1),rho_bulk(1),
     :         A_Bond(1),eps_IR(1)
         if(ios.lt.0)exit
         if(ios.ne.0)stop 1
         rs=R(1)
         ms=4.d0*pi*rs**3*rho_bulk(1)/3.d0
         gm=m(1)*AU**3/day**2
         rot(:,1)=s(:,1)*omega(1)*DEGRAD
         th=sqrt(K_th(1)*rho_surf(1)*C_th(1))
         call yarko_omega(1,istat)
         call yarko_seasonal(1,m,istat)
         ctmp=koefcos(:,1)
         stmp=koefsin(:,1)
         do i=1,ns
            read(*,*) osc_elmts(6,1),x(1,:),vel(:,1)
            ir(1)=1.d0/norm2(x(1,:))
            acc=0.d0
            call sw_force(1,[.true.],[gm],[ms],[rs],
     :          transpose(x(1:1,:))*AU,vel*AU/day,acc,rot,
     :          [eps_IR(1)],[th],[A_Bond(1)],[0.25d0],
     :          lum,1.d0/cv**2,sigma,25000.d0,'VERAS',1.02d6)
            linear=0.d0
            call sw_force(1,[.true.],[gm],[ms],[rs],
     :          transpose(x(1:1,:))*AU,vel*AU/day,linear,rot,
     :          [eps_IR(1)],[th],[A_Bond(1)],[0.25d0],
     :          lum,1.d0/cv**2,sigma,25000.d0,'VOKROUHLICKY',
     :          rho_surf(1)*C_th(1))
            do j=1,2
               f(1,:)=0.d0
               koefcos(:,1)=ctmp*(2-j)
               koefsin(:,1)=stmp*(2-j)
               call getacc_yarko(1,1,m,p,p,p,x(1,1),x(1,2),x(1,3),
     :            istat,ir,f(1,1),f(1,2),f(1,3))
               if(j.eq.1)saved=f(1,:)
            enddo
            write(*,'(12ES26.17)') acc(:,1)*day**2/AU,
     :                             f(1,:),saved-f(1,:),
     :                             linear(:,1)*day**2/AU
         enddo
      enddo
      end
