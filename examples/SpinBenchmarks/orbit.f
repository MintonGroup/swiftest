c Isolated one-planet, one-tracer comparison with Broz's RMVS3.
      program orbit
      include 'swift.inc'
      include 'yarko/spin.inc'
      include 'yarko/yarko.inc'
      include 'yarko/yorp.inc'
      include 'pr/pr.inc'
      include 'filter/filter.inc'
      include 'filter/cb_oscel.inc'
      integer it, ntp, istat(NTPMAX,NSTAT),i,j,k,ns,nsub,mode,ia
      real*8 m(NPLMAX), x(NTPMAX,6), p(NPLMAX,6), dt, dtout, t
      real*8 rstat(NTPMAX,NSTATR),hill_scale(NPLMAX),e(6),dy
      common /hill/ hill_scale
      ntp=0
      call io_init_yorp('yorp.in',ntp,dy,dtout)
      call io_init_yarko('yarko.in',ntp)
      x=0
      p=0
      m=0
      read(*,*) mode,ns,nsub,dy,m(1:2),omega(1),s(:,1)
      read(*,*) p(2,:)
      read(*,*) x(1,:)
      it=0
      istat=0
      rstat=0
      hill_scale=1
      use_yarko=mode.gt.0
      is_forward=.true.
      use_prdrag=.false.
      dt=dy/nsub
      t=0.d0
      do i=0,ns
         call orbel_xv2el(x(1,1),x(1,2),x(1,3),x(1,4),x(1,5),
     :      x(1,6),m(1),ia,e(1),e(2),e(3),e(5),e(4),e(6))
         osc_elmts(:,1)=e
         t0=t
         if(mode.eq.2.and.i.gt.0)then
            call yorp_evolve(t,1,dy,m,x(1,1),x(1,2),x(1,3),
     :         x(1,4),x(1,5),x(1,6),istat)
         endif
         call yarko_omega(1,istat)
         call yarko_seasonal(1,m,istat)
         write(*,'(A,10ES26.17)') 'DATA ', x(1,:),omega(1),s(:,1)
         if(i.eq.ns)exit
         do j=1,nsub
            call rmvs3_step(it,t,2,1,m,0.d0,0.d0,p(1,1),p(1,2),
     :        p(1,3),p(1,4),p(1,5),p(1,6),x(1,1),x(1,2),x(1,3),
     :        x(1,4),x(1,5),x(1,6),istat,rstat,dt)
            if(istat(1,1).ne.0)stop 2
            t=t+dt
         enddo
      enddo
      end
