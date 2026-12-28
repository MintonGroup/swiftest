! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(ias15) s_ias15_step
   !! The IAS15 step, ported from integrator_ias15.c of REBOUND (Copyright (c) 2011-2012 Hanno Rein, Dave Spiegel;
   !! (c) 2002-2004 Pasquale Tricarico; GPL version 3 or later). The constants and the order of every sum are REBOUND's.
   !! This file must be compiled without value-unsafe optimizations: the compensated summations depend on the exact
   !! rounding of each operation.
   use, intrinsic :: ieee_arithmetic, only : ieee_is_normal
   implicit none

   real(DP), parameter :: SAFETY = 0.25_DP
      !! Largest change of the sub-step from one to the next: a sub-step whose successor would be shorter than this
      !! fraction of it is rejected, and none is followed by one more than 1 / SAFETY times as long
   integer(I4B), parameter :: NSPIN = NDIM + 1
      !! Components of the central body's spin: the change in its angular momentum, then its rotation phase
   integer(I4B), parameter :: MAXITER = 12
      !! Most iterations of the predictor-corrector
   real(DP), parameter :: PC_TOL = 1.0e-16_DP
      !! Change in the last coefficient, relative to the largest acceleration, that ends the predictor-corrector
   real(DP), parameter :: RATIO_MAX = 20.0_DP
      !! Growth of the sub-step beyond which the next sub-step is not predicted from the last
   real(DP), parameter :: TURN_MIN = 1.0e-3_DP
      !! Angle (rad) an attitude must turn through in a sub-step to take part in choosing the next. The error of a sub-step
      !! in a turn of angle theta is of order theta**8, below round-off for a smaller turn, and the rate of an attitude that
      !! does not turn is round-off, whose coefficients look like a timescale of a few sub-steps however short they are.

   real(DP), dimension(0:7), parameter :: H = [0.0_DP, 0.0562625605369221464656521910318_DP, &
      0.180240691736892364987579942780_DP, 0.352624717113169637373907769648_DP, 0.547153626330555383001448554766_DP, &
      0.734210177215410531523210605558_DP, 0.885320946839095768090359771030_DP, 0.977520613561287501891174488626_DP]
      !! Gauss-Radau spacings

   real(DP), dimension(0:27), parameter :: RR = [0.0562625605369221464656522_DP, 0.1802406917368923649875799_DP, &
      0.1239781311999702185219278_DP, 0.3526247171131696373739078_DP, 0.2963621565762474909082556_DP, &
      0.1723840253762772723863278_DP, 0.5471536263305553830014486_DP, 0.4908910657936332365357964_DP, &
      0.3669129345936630180138686_DP, 0.1945289092173857456275408_DP, 0.7342101772154105315232106_DP, &
      0.6779476166784883850575584_DP, 0.5539694854785181665356307_DP, 0.3815854601022408941493028_DP, &
      0.1870565508848551485217621_DP, 0.8853209468390957680903598_DP, 0.8290583863021736216247076_DP, &
      0.7050802551022034031027798_DP, 0.5326962297259261307164520_DP, 0.3381673205085403850889112_DP, &
      0.1511107696236852365671492_DP, 0.9775206135612875018911745_DP, 0.9212580530243653554255223_DP, &
      0.7972799218243951369035945_DP, 0.6248958964481178645172667_DP, 0.4303669872307321188897259_DP, &
      0.2433104363458769703679639_DP, 0.0921996667221917338008147_DP]
      !! Differences of the spacings

   real(DP), dimension(0:20), parameter :: C = [-0.0562625605369221464656522_DP, 0.0101408028300636299864818_DP, &
      -0.2365032522738145114532321_DP, -0.0035758977292516175949345_DP, 0.0935376952594620658957485_DP, &
      -0.5891279693869841488271399_DP, 0.0019565654099472210769006_DP, -0.0547553868890686864408084_DP, &
      0.4158812000823068616886219_DP, -1.1362815957175395318285885_DP, -0.0014365302363708915424460_DP, &
      0.0421585277212687077072973_DP, -0.3600995965020568122897665_DP, 1.2501507118406910258505441_DP, &
      -1.8704917729329500633517991_DP, 0.0012717903090268677492943_DP, -0.0387603579159067703699046_DP, &
      0.3609622434528459832253398_DP, -1.4668842084004269643701553_DP, 2.9061362593084293014237913_DP, &
      -2.7558127197720458314421588_DP]
      !! Coefficients that convert g to b

   real(DP), dimension(0:20), parameter :: D = [0.0562625605369221464656522_DP, 0.0031654757181708292499905_DP, &
      0.2365032522738145114532321_DP, 0.0001780977692217433881125_DP, 0.0457929855060279188954539_DP, &
      0.5891279693869841488271399_DP, 0.0000100202365223291272096_DP, 0.0084318571535257015445000_DP, &
      0.2535340690545692665214616_DP, 1.1362815957175395318285885_DP, 0.0000005637641639318207610_DP, &
      0.0015297840025004658189490_DP, 0.0978342365324440053653648_DP, 0.8752546646840910912297246_DP, &
      1.8704917729329500633517991_DP, 0.0000000317188154017613665_DP, 0.0002762930909826476593130_DP, &
      0.0360285539837364596003871_DP, 0.5767330002770787313544596_DP, 2.2485887607691597933926895_DP, &
      2.7558127197720458314421588_DP]
      !! Coefficients that convert b to g

   real(DP), dimension(0:7), parameter :: W = [0.03125_DP, 0.185358154802979278540728972807180754479812609_DP, &
      0.304130620646785128975743291458180383736715043_DP, 0.376517545389118556572129261157225608762708603_DP, &
      0.391572167452493593082499533303669362149363727_DP, 0.347014795634501068709955597003528601733139176_DP, &
      0.249647901329864963257869294715235590174262844_DP, 0.114508814744257199342353731044292225247093225_DP]
      !! Weights of the Gauss-Radau quadrature at the spacings H, for an interval of length 2

contains

   module subroutine ias15_step_orbits(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Advances every body from t to t + dt in as many adaptive sub-steps as the accuracy param%ias15_epsilon needs. The
      !! first sub-step is the one the last step proposed; the last ends at t + dt. A sub-step that would leave less than
      !! itself to the end is shortened to half of what is left, so no sliver of a sub-step is taken at the end. Collisions
      !! are found after each sub-step (see ias15_collision_check); the bodies that result go on from there.
      !!
      !! The retry of rejected sub-steps follows reb_integrator_ias15_step of REBOUND's integrator_ias15.c (Hanno Rein &
      !! Dave Spiegel; GPL-3)
      !!
      !! The rotation of the bodies with an attitude, and the response of their figures, are integrated with the orbits
      !! (swiftest_rotation_ode_rates), so the kicks and the free drift of the other integrators are left out
      !! (nbody_system%lrotation_in_orbits).
      implicit none
      ! Arguments
      class(ias15_nbody_system),  target, intent(inout) :: self
         !! IAS15 nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time at the start of the step
      real(DP),                   intent(in)    :: dt
         !! Step size
      ! Internals
      real(DP) :: tdone, dt_try, remaining, Icb
      logical  :: lfinal, lspin, lcheck, lchanged, lphase

      if (self%pl%nbody + self%tp%nbody == 0) return

      Icb = self%cb%Ip(3) * self%cb%mass * self%cb%radius**2
      lspin = spin_integrated()
      ! Collisions between bodies need their radii (param%lclose); those with the central body need param%rmin
      lcheck = param%lclose .or. (param%rmin >= 0.0_DP)

      call ias15_step_load(self, param, t)
      lphase = lspin
      if ((param%ias15_epsilon <= 0.0_DP) .or. (self%dt_proposal <= 0.0_DP)) self%dt_proposal = dt

      tdone = 0.0_DP
      do
         remaining = dt - tdone
         if (self%dt_proposal >= remaining) then
            dt_try = remaining
            lfinal = .true.
         else if (2 * self%dt_proposal > remaining) then
            dt_try = 0.5_DP * remaining
            lfinal = .false.
         else
            dt_try = self%dt_proposal
            lfinal = .false.
         end if
         if (.not. (t + tdone + dt_try > t + tdone)) then
            write(param%display_unit, *) "ias15_step_orbits: the sub-step is too short to advance the time at t = ", &
                                         t + tdone
            call base_util_exit(FAILURE, param%display_unit)
         end if
         if (lcheck) then
            self%xs(:) = self%x0(:)
            self%vs(:) = self%v0(:)
         end if
         if (.not. ias15_step_try(self, param, t + tdone, dt_try, lspin, Icb)) cycle
         if (lcheck) then
            call ias15_collision_check(self, param, t + tdone + dt_try, dt_try, lchanged)
            if (lchanged) then
               ! The step goes on with the bodies the collisions left
               if (self%pl%nbody + self%tp%nbody == 0) exit
               lspin = spin_integrated()
               call ias15_step_load(self, param, t + tdone + dt_try)
               lphase = lphase .or. lspin
            end if
         end if
         if (lfinal) exit
         tdone = tdone + dt_try
      end do
      ! The rotation phase at the end of the step is the one integrated with the spin
      if (lphase) self%cb%rotphase_end = modulo(self%cb%rotphase, 360.0_DP)

      return

   contains

      function spin_integrated() result(lspin_on)
         !! author: David A. Minton
         !!
         !! Whether the central body's spin is integrated with the orbits as a spin about its axis: it must be spinning and
         !! non-spherical, with massive bodies or external perturbers to torque it. One with an attitude rotates with the
         !! other bodies that have one (swiftest_rotation_ode_rates).
         implicit none
         ! Result
         logical :: lspin_on
            !! The central body's spin is integrated

         lspin_on = param%lnon_spherical_cb .and. param%lrotation .and. ((self%pl%nbody > 0) .or. allocated(self%ext_pert))
         if (lspin_on) lspin_on = (dot_product(self%cb%rot(:), self%cb%rot(:)) > 0.0_DP) .and. (Icb > 0.0_DP) &
                                  .and. (.not. self%cb%is_rigid())

         return
      end function spin_integrated

   end subroutine ias15_step_orbits


   module subroutine ias15_step_pl(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! The massive bodies cannot be stepped without the test particles: every body is integrated at the same time (see
      !! ias15_step_orbits)
      implicit none
      ! Arguments
      class(ias15_pl),              intent(inout) :: self
         !! IAS15 massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Simulation time
      real(DP),                     intent(in)    :: dt
         !! Step size

      write(param%display_unit, *) "ias15_step_pl: IAS15 steps every body together; call the system's step instead"
      call base_util_exit(FAILURE, param%display_unit)

      return
   end subroutine ias15_step_pl


   module subroutine ias15_step_tp(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! The test particles cannot be stepped without the massive bodies: every body is integrated at the same time (see
      !! ias15_step_orbits)
      implicit none
      ! Arguments
      class(ias15_tp),              intent(inout) :: self
         !! IAS15 test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Simulation time
      real(DP),                     intent(in)    :: dt
         !! Step size

      write(param%display_unit, *) "ias15_step_tp: IAS15 steps every body together; call the system's step instead"
      call base_util_exit(FAILURE, param%display_unit)

      return
   end subroutine ias15_step_tp


   function ias15_step_try(self, param, t0, dt, lspin, Icb) result(lok)
      !! author: David A. Minton
      !!
      !! Ported from reb_integrator_ias15_step_try of REBOUND's integrator_ias15.c (Hanno Rein & Dave Spiegel; GPL-3)
      !!
      !! Tries one sub-step from t0 to t0 + dt. The accelerations over the
      !! sub-step are a polynomial in time whose coefficients b are found by predictor-corrector iteration at the
      !! Gauss-Radau spacings. If the sub-step that follows it should be much shorter, it is rejected and the bodies are
      !! put back as they were; otherwise the bodies move to the end of it, the energy ledger books the work and torque
      !! of the non-gravitational forces, of the external perturbers' torques on the spins and of the tides of the figures
      !! that respond, integrated over the sub-step by Gauss-Radau quadrature, and the next sub-step is proposed by the
      !! criterion of Pham, Rein & Spiegel (2024), with the attitude of each body that has one and each relaxation mode of a
      !! figure that responds taken as a body.
      implicit none
      ! Arguments
      class(ias15_nbody_system),  target, intent(inout) :: self
         !! IAS15 nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t0
         !! Time at the start of the sub-step
      real(DP),                   intent(in)    :: dt
         !! Length of the sub-step
      logical,                    intent(in)    :: lspin
         !! The central body's spin takes the torque of its non-spherical field
      real(DP),                   intent(in)    :: Icb
         !! Moment of inertia of the central body about its spin axis
      ! Result
      logical :: lok
         !! True if the sub-step was taken; false if it was rejected
      ! Internals
      integer(I4B) :: i, k, j, m, n, n3, nb3, iter, nrec, s, cs, kcb
      real(DP) :: hn, tmp, gk, gkcs, err, errlast, maxak, maxb6ktmp, maxaq, maxdq, maxax, maxdx, dt_done, dt_new, dt_ref
      real(DP) :: min_ts2
      real(DP) :: xk, vk, dE
      real(DP), dimension(NDIM) :: dL
         !! Power of the external perturbers' torque on the central body's spin, at each node
      real(DP), dimension(NDIM, 0:7) :: Text
         !! Torque of the external perturbers on the central body's spin, at each node
      real(DP), dimension(ROT_ODE_NRATES, 0:7) :: Rrot
         !! What the rotation of the bodies with an attitude gives the ledgers, at each node (swiftest_rotation_ode_rates)
      real(DP), dimension(NDIM) :: dLbefore, dLcb
         !! Change in the central body's spin angular momentum at the start of the sub-step, as a spin about its axis and
         !! with an attitude
      logical :: lfound, lext

      associate(x0 => self%x0, v0 => self%v0, a0 => self%a0, at => self%at, csx => self%csx, csv => self%csv, &
                g => self%g, b => self%b, e => self%e, csb => self%csb, xn => self%xn, vn => self%vn, &
                npl => self%pl%nbody, ntp => self%tp%nbody)
         n3 = size(x0)
         nb3 = NDIM * (npl + ntp)

         ! Predict the coefficients from those of the last sub-step
         if (self%dt_last_done /= 0.0_DP) then
            call ias15_step_predict(dt / self%dt_last_done, self%er, self%br, e, b)
         else
            e(:,:) = 0.0_DP
            b(:,:) = 0.0_DP
         end if

         ! The accelerations at the start
         call ias15_step_put(self, param, x0, v0, t0, lspin, Icb)
         call ias15_step_accel(self, param, t0, a0, lspin, lext, Text(:, 0), Rrot(:, 0))
         nrec = 0
         if (param%lenergy .and. allocated(self%ledger_accel)) nrec = size(self%ledger_accel)
         ! The ledger's buffers are allocated again only when there are more ledger accelerations
         if (allocated(self%ledger_power)) then
            if (size(self%ledger_power, 1) < nrec) deallocate(self%ledger_power, self%ledger_torque)
         end if
         if (.not. allocated(self%ledger_power)) allocate(self%ledger_power(nrec, 0:7), self%ledger_torque(NDIM, nrec, 0:7))
         if (nrec > 0) call ias15_step_ledger_rates(self, nrec, self%ledger_power(1:nrec, 0), &
                                                    self%ledger_torque(:, 1:nrec, 0))

         do k = 1, n3
            g(k, 0) = b(k, 6) * D(15) + b(k, 5) * D(10) + b(k, 4) * D(6) + b(k, 3) * D(3) + b(k, 2) * D(1) &
                    + b(k, 1) * D(0) + b(k, 0)
            g(k, 1) = b(k, 6) * D(16) + b(k, 5) * D(11) + b(k, 4) * D(7) + b(k, 3) * D(4) + b(k, 2) * D(2) + b(k, 1)
            g(k, 2) = b(k, 6) * D(17) + b(k, 5) * D(12) + b(k, 4) * D(8) + b(k, 3) * D(5) + b(k, 2)
            g(k, 3) = b(k, 6) * D(18) + b(k, 5) * D(13) + b(k, 4) * D(9) + b(k, 3)
            g(k, 4) = b(k, 6) * D(19) + b(k, 5) * D(14) + b(k, 4)
            g(k, 5) = b(k, 6) * D(20) + b(k, 5)
            g(k, 6) = b(k, 6)
         end do
         csb(:,:) = 0.0_DP

         ! The predictor-corrector, which stops when the coefficients have converged, when they stop converging, or after
         ! MAXITER iterations
         err = 1.0e300_DP
         errlast = 2.0_DP
         iter = 0
         do
            if (err < PC_TOL) exit
            if ((iter > 2) .and. (errlast <= err)) exit
            if (iter >= MAXITER) then
               self%niter_exceeded = self%niter_exceeded + 1
               if (self%niter_exceeded == 10) write(param%display_unit, *) "IAS15: at least 10 predictor-corrector " &
                  // "iterations did not converge, which typically means that the sub-steps are too long"
               exit
            end if
            errlast = err
            err = 0.0_DP
            iter = iter + 1

            do n = 1, 7
               hn = H(n)
               ! The positions and velocities at the node, from the current coefficients
               do k = 1, n3
                  xk = -csx(k) + ((((((((b(k, 6) * 7.0_DP * hn / 9.0_DP + b(k, 5)) * 3.0_DP * hn / 4.0_DP + b(k, 4)) &
                       * 5.0_DP * hn / 7.0_DP + b(k, 3)) * 2.0_DP * hn / 3.0_DP + b(k, 2)) * 3.0_DP * hn / 5.0_DP &
                       + b(k, 1)) * hn / 2.0_DP + b(k, 0)) * hn / 3.0_DP + a0(k)) * dt * hn / 2.0_DP + v0(k)) * dt * hn
                  xn(k) = xk + x0(k)
                  vk = -csv(k) + (((((((b(k, 6) * 7.0_DP * hn / 8.0_DP + b(k, 5)) * 6.0_DP * hn / 7.0_DP + b(k, 4)) &
                       * 5.0_DP * hn / 6.0_DP + b(k, 3)) * 4.0_DP * hn / 5.0_DP + b(k, 2)) * 3.0_DP * hn / 4.0_DP &
                       + b(k, 1)) * 2.0_DP * hn / 3.0_DP + b(k, 0)) * hn / 2.0_DP + a0(k)) * dt * hn
                  vn(k) = vk + v0(k)
               end do
               call ias15_step_put(self, param, xn, vn, t0 + dt * hn, lspin, Icb)
               call ias15_step_accel(self, param, t0 + dt * hn, at, lspin, lext, Text(:, n), Rrot(:, n))
               if (nrec > 0) call ias15_step_ledger_rates(self, nrec, self%ledger_power(1:nrec, n), &
                                                          self%ledger_torque(:, 1:nrec, n))

               ! Improve g and b. Coefficient j = n - 1 is the divided difference of the accelerations at the nodes up to
               ! n; s and cs are where the constants for it start in RR and C.
               j = n - 1
               s = n * (n - 1) / 2
               cs = (n - 1) * (n - 2) / 2
               maxak = 0.0_DP
               maxb6ktmp = 0.0_DP
               maxaq = 0.0_DP
               maxdq = 0.0_DP
               maxax = 0.0_DP
               maxdx = 0.0_DP
               do k = 1, n3
                  tmp = g(k, j)
                  gk = at(k)
                  gkcs = 0.0_DP
                  call add_cs(gk, gkcs, -a0(k))
                  call add_cs(gk, gkcs, 0.0_DP)
                  gk = gk / RR(s)
                  do m = 0, j - 1
                     gk = (gk - g(k, m)) / RR(s + 1 + m)
                  end do
                  g(k, j) = gk
                  tmp = g(k, j) - tmp
                  do m = 0, j - 1
                     call add_cs(b(k, m), csb(k, m), tmp * C(cs + m))
                  end do
                  call add_cs(b(k, j), csb(k, j), tmp)
                  ! The iteration has converged when the last coefficient stops changing, relative to the largest
                  ! acceleration of the bodies, that of the attitudes relative to their largest rate, and that of the
                  ! relaxation modes relative to theirs (the other rates of the rotation, and the change in the central
                  ! body's spin, are left out)
                  if (n == 7) then
                     if (k <= nb3) then
                        if (ieee_is_normal(at(k)) .and. abs(at(k)) > maxak) maxak = abs(at(k))
                        if (ieee_is_normal(tmp) .and. abs(tmp) > maxb6ktmp) maxb6ktmp = abs(tmp)
                     else if (self%lq_ias(k)) then
                        if (ieee_is_normal(at(k)) .and. abs(at(k)) > maxaq) maxaq = abs(at(k))
                        if (ieee_is_normal(tmp) .and. abs(tmp) > maxdq) maxdq = abs(tmp)
                     else if (self%lx_ias(k)) then
                        if (ieee_is_normal(at(k)) .and. abs(at(k)) > maxax) maxax = abs(at(k))
                        if (ieee_is_normal(tmp) .and. abs(tmp) > maxdx) maxdx = abs(tmp)
                     end if
                  end if
               end do
               if (n == 7) then
                  err = 0.0_DP
                  if (maxak > 0.0_DP) err = maxb6ktmp / maxak
                  if (maxaq > 0.0_DP) err = max(err, maxdq / maxaq)
                  if (maxax > 0.0_DP) err = max(err, maxdx / maxax)
               end if
            end do
         end do

         dt_done = dt
         if (param%ias15_epsilon > 0.0_DP) then
            ! The length of the next sub-step, from the shortest timescale of the bodies' motion (Pham, Rein & Spiegel
            ! 2024)
            lfound = .false.
            min_ts2 = 0.0_DP
            do i = 1, npl + ntp
               if (self%lmask_ias(i)) call ias15_step_timescale(a0, b, NDIM * (i - 1) + 1, NDIM * i, lfound, min_ts2)
            end do
            ! An attitude turns through twice its rate (of a unit quaternion) times the sub-step
            do k = nb3 + 1, n3
               if (self%lq_ias(k) .and. (.not. self%lq_ias(k - 1))) then
                  if (2.0_DP * norm2(a0(k:k + 3)) * abs(dt_done) >= TURN_MIN) &
                     call ias15_step_timescale(a0, b, k, k + 3, lfound, min_ts2)
               end if
            end do
            if (self%rot_ode_n > 0) then
               do i = 1, size(self%rot_ode_modes)
                  k = nb3 + self%rot_ode_modes(i) + 1
                  call ias15_step_timescale(a0, b, k, k + 5, lfound, min_ts2)
               end do
            end if
            if (lfound) then
               dt_new = sqrt(min_ts2) * dt_done * sqrt7(param%ias15_epsilon * 5040.0_DP)
            else
               dt_new = dt_done / SAFETY
            end if

            if (abs(dt_new / dt_done) < SAFETY) then
               ! Much too long: put the bodies back and try again with the shorter sub-step
               call ias15_step_put(self, param, x0, v0, t0, lspin, Icb)
               self%dt_proposal = dt_new
               lok = .false.
               return
            end if
            ! Do not lengthen the sub-step too much at once. A sub-step shortened to reach the end of the step does not
            ! hold back the next one.
            dt_ref = max(dt_done, self%dt_proposal)
            if (dt_new / dt_ref > 1.0_DP / SAFETY) dt_new = dt_ref / SAFETY
            self%dt_proposal = dt_new
         end if

         ! The positions and velocities at the end. dt_done * dt_done is not precalculated, to avoid biased round-off.
         if (lspin) dLbefore(:) = v0(n3 - NSPIN + 1:n3 - 1)
         kcb = -1
         if (self%rot_ode_n > 0) then
            if (self%rot_ode_offset(0) >= 0) kcb = nb3 + self%rot_ode_offset(0) + 4
         end if
         if (kcb > 0) dLcb(:) = v0(kcb + 1:kcb + NDIM)
         do k = 1, n3
            call add_cs(x0(k), csx(k), b(k, 6) / 72.0_DP * dt_done * dt_done)
            call add_cs(x0(k), csx(k), b(k, 5) / 56.0_DP * dt_done * dt_done)
            call add_cs(x0(k), csx(k), b(k, 4) / 42.0_DP * dt_done * dt_done)
            call add_cs(x0(k), csx(k), b(k, 3) / 30.0_DP * dt_done * dt_done)
            call add_cs(x0(k), csx(k), b(k, 2) / 20.0_DP * dt_done * dt_done)
            call add_cs(x0(k), csx(k), b(k, 1) / 12.0_DP * dt_done * dt_done)
            call add_cs(x0(k), csx(k), b(k, 0) / 6.0_DP * dt_done * dt_done)
            call add_cs(x0(k), csx(k), a0(k) / 2.0_DP * dt_done * dt_done)
            call add_cs(x0(k), csx(k), v0(k) * dt_done)
            call add_cs(v0(k), csv(k), b(k, 6) / 8.0_DP * dt_done)
            call add_cs(v0(k), csv(k), b(k, 5) / 7.0_DP * dt_done)
            call add_cs(v0(k), csv(k), b(k, 4) / 6.0_DP * dt_done)
            call add_cs(v0(k), csv(k), b(k, 3) / 5.0_DP * dt_done)
            call add_cs(v0(k), csv(k), b(k, 2) / 4.0_DP * dt_done)
            call add_cs(v0(k), csv(k), b(k, 1) / 3.0_DP * dt_done)
            call add_cs(v0(k), csv(k), b(k, 0) / 2.0_DP * dt_done)
            call add_cs(v0(k), csv(k), a0(k) * dt_done)
         end do
         call ias15_step_put(self, param, x0, v0, t0 + dt_done, lspin, Icb)
         ! The modes that slip by friction go on from where the sub-step left them
         if (self%rot_ode_n > 0) call swiftest_rotation_ode_commit(self)
         if (kcb > 0) then
            ! The same for a central body with an attitude
            call swiftest_obl_keep_cb_spin_length(self%cb, dLcb)
            v0(kcb + 1:kcb + NDIM) = self%cb%dL(:)
            csv(kcb + 1:kcb + NDIM) = 0.0_DP
         end if
         if (lspin) then
            ! Keep the length of the spin from the sub-step's change alone, free of the round-off of adding it (see
            ! swiftest_obl_keep_cb_spin_length), and go on from the corrected spin
            call swiftest_obl_keep_cb_spin_length(self%cb, dLbefore)
            v0(n3 - NSPIN + 1:n3 - 1) = self%cb%dL(:)
            csv(n3 - NSPIN + 1:n3 - 1) = 0.0_DP
         end if

         ! The work and torque of each non-gravitational force over the sub-step
         do k = 1, nrec
            if (self%ledger_accel(k)%nbody /= npl) cycle
            dE = 0.0_DP
            dL(:) = 0.0_DP
            do n = 0, 7
               dE = dE + W(n) * self%ledger_power(k, n)
               dL(:) = dL(:) + W(n) * self%ledger_torque(:, k, n)
            end do
            call self%book_ledger(self%ledger_accel(k)%id, dE=0.5_DP * dt_done * dE, dL=0.5_DP * dt_done * dL(:))
         end do
         ! The torque of the external perturbers on the central body's spin. Its energy is not booked: the turn of the spin
         ! changes the rotational energy and the potential energies in the central body's field (that of the perturbers
         ! included, see swiftest_ext_pert_potential) by amounts that add up to zero (issue #288)
         if (lext .and. param%lenergy .and. allocated(self%ledger)) then
            if (self%ledger_id_ext_pert == 0) self%ledger_id_ext_pert = self%get_ledger_id("external_perturbers")
            dL(:) = 0.0_DP
            do n = 0, 7
               dL(:) = dL(:) + W(n) * Text(:, n)
            end do
            call self%book_ledger(self%ledger_id_ext_pert, dL=0.5_DP * dt_done * dL(:))
         end if

         ! The tides of the figures that respond and the external perturbers' torques on the figures, with the rotation
         if ((self%rot_ode_n > 0) .and. param%lenergy .and. allocated(self%ledger)) call book_rotation()

         self%br(:,:) = b(:,:)
         self%er(:,:) = e(:,:)
         self%dt_last_done = dt_done
         lok = .true.
      end associate

      return

   contains

      subroutine book_rotation()
         !! author: David A. Minton
         !!
         !! Books what the rotation of the bodies with an attitude did over the sub-step: the energy that went into the tides,
         !! and the energy and angular momentum that the external perturbers gave the spins, integrated by the quadrature
         implicit none
         real(DP), dimension(ROT_ODE_NRATES) :: total
         integer(I4B) :: nn, id

         total(:) = 0.0_DP
         do nn = 0, 7
            total(:) = total(:) + W(nn) * Rrot(:, nn)
         end do
         total(:) = 0.5_DP * dt_done * total(:)
         if (total(1) /= 0.0_DP) then
            if (self%ledger_id_tides == 0) self%ledger_id_tides = self%get_ledger_id("tides")
            if (self%ledger_id_tides > 0) call self%book_ledger(self%ledger_id_tides, dE=total(1))
         end if
         if (any(total(6:9) /= 0.0_DP)) then
            id = self%get_ledger_id("facet_radiation")
            if (id > 0) call self%book_ledger(id, dE=total(6), dL=total(7:9))
         end if
         if (any(total(2:5) /= 0.0_DP)) then
            if (self%ledger_id_ext_pert == 0) self%ledger_id_ext_pert = self%get_ledger_id("external_perturbers")
            if (self%ledger_id_ext_pert > 0) call self%book_ledger(self%ledger_id_ext_pert, dE=total(2), dL=total(3:5))
         end if

         return
      end subroutine book_rotation

   end function ias15_step_try


   pure subroutine ias15_step_timescale(a0, b, k0, k1, lfound, min_ts2)
      !! author: David A. Minton
      !!
      !! Ported from reb_integrator_ias15_step_try of REBOUND's integrator_ias15.c (Hanno Rein & Dave Spiegel; GPL-3)
      !!
      !! The square of the shortest timescale of the accelerations a0(k0:k1) of a body over the sub-step, relative to its
      !! length, from their coefficients b (Pham, Rein & Spiegel 2024), taken into min_ts2 if it is the shortest so far.
      !! A body with no acceleration, or with one that is not finite, is skipped. So is a zero timescale.
      implicit none
      ! Arguments
      real(DP), dimension(:),     contiguous, intent(in)    :: a0
         !! Accelerations at the start of the sub-step
      real(DP), dimension(:, 0:), contiguous, intent(in)    :: b
         !! Their coefficients over the sub-step
      integer(I4B),                           intent(in)    :: k0, k1
         !! The components of the body
      logical,                                intent(inout) :: lfound
         !! A timescale was found
      real(DP),                               intent(inout) :: min_ts2
         !! The shortest so far
      ! Internals
      integer(I4B) :: k
      real(DP) :: a0i, y2, y3, y4, tmp, ts2

      a0i = 0.0_DP
      y2 = 0.0_DP
      y3 = 0.0_DP
      y4 = 0.0_DP
      do k = k0, k1
         a0i = a0i + a0(k) * a0(k)
         tmp = a0(k) + b(k, 0) + b(k, 1) + b(k, 2) + b(k, 3) + b(k, 4) + b(k, 5) + b(k, 6)
         y2 = y2 + tmp * tmp
         tmp = b(k, 0) + 2.0_DP * b(k, 1) + 3.0_DP * b(k, 2) + 4.0_DP * b(k, 3) + 5.0_DP * b(k, 4) &
             + 6.0_DP * b(k, 5) + 7.0_DP * b(k, 6)
         y3 = y3 + tmp * tmp
         tmp = 2.0_DP * b(k, 1) + 6.0_DP * b(k, 2) + 12.0_DP * b(k, 3) + 20.0_DP * b(k, 4) &
             + 30.0_DP * b(k, 5) + 42.0_DP * b(k, 6)
         y4 = y4 + tmp * tmp
      end do
      ! Fortran's ieee_is_normal is true for zero, unlike C's isnormal in REBOUND, so zero is tested for as well. A block
      ! with no acceleration (an attitude that does not turn) has only round-off in b, which gives no timescale.
      if ((a0i <= 0.0_DP) .or. (.not. ieee_is_normal(a0i))) return
      ts2 = 2.0_DP * y2 / (y3 + sqrt(y4 * y2))
      if ((ts2 > 0.0_DP) .and. ieee_is_normal(ts2) .and. ((.not. lfound) .or. (ts2 < min_ts2))) then
         min_ts2 = ts2
         lfound = .true.
      end if

      return
   end subroutine ias15_step_timescale


   subroutine ias15_step_load(self, param, t)
      !! author: David A. Minton
      !!
      !! Loads the bodies' positions and velocities as the start of the next sub-step. If the bodies are not the ones the
      !! state was built for, or were moved since the last sub-step (by a discard, a collision or the tides), the state is
      !! built afresh: the prediction of the next sub-step and the round-off kept by compensated summation are discarded.
      !! The length of the next sub-step is kept. The rotation of the bodies with an attitude follows the bodies
      !! (swiftest_rotation_ode_layout); a part of it changed since the last sub-step loses the round-off kept for it.
      !!
      !! Its storage follows reb_integrator_ias15_alloc of REBOUND's integrator_ias15.c (Hanno Rein & Dave Spiegel; GPL-3)
      implicit none
      ! Arguments
      class(ias15_nbody_system), target, intent(inout) :: self
         !! IAS15 nbody system object
      class(swiftest_parameters),        intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                          intent(in)    :: t
         !! Time at the start of the next sub-step
      ! Internals
      integer(I4B) :: i, k, n3, nb3, nrot, o
      logical :: lrebuild
      real(DP), dimension(:), allocatable, save :: y
         !! The rotation state, kept between calls so that a sub-step does not allocate

      associate(cb => self%cb, pl => self%pl, tp => self%tp, npl => self%pl%nbody, ntp => self%tp%nbody)
         nrot = 0
         if (self%lrotation_in_orbits) then
            call swiftest_rotation_ode_layout(self, param, t)
            nrot = self%rot_ode_n
         end if
         nb3 = NDIM * (npl + ntp)
         n3 = nb3 + nrot + NSPIN
         lrebuild = (npl /= self%npl_ias) .or. (ntp /= self%ntp_ias)
         if (allocated(self%x0)) lrebuild = lrebuild .or. (size(self%x0) /= n3)
         if (.not. lrebuild) then
            do i = 1, npl
               k = NDIM * (i - 1)
               if ((pl%id(i) /= self%id_ias(i)) .or. (pl%lmask(i) .neqv. self%lmask_ias(i)) &
                   .or. any(pl%rh(:, i) /= self%x0(k + 1:k + NDIM)) .or. any(pl%vh(:, i) /= self%v0(k + 1:k + NDIM))) then
                  lrebuild = .true.
                  exit
               end if
            end do
         end if
         if (.not. lrebuild) then
            do i = 1, ntp
               k = NDIM * (npl + i - 1)
               if ((tp%id(i) /= self%id_ias(npl + i)) .or. (tp%lmask(i) .neqv. self%lmask_ias(npl + i)) &
                   .or. any(tp%rh(:, i) /= self%x0(k + 1:k + NDIM)) .or. any(tp%vh(:, i) /= self%v0(k + 1:k + NDIM))) then
                  lrebuild = .true.
                  exit
               end if
            end do
         end if

         if (lrebuild) then
            ! The arrays are allocated again only when the number of bodies changes
            if (allocated(self%x0)) then
               if (size(self%x0) /= n3) then
                  deallocate(self%x0, self%v0, self%a0, self%at, self%csx, self%csv, self%xn, self%vn, self%xs, self%vs)
                  deallocate(self%g, self%b, self%e, self%br, self%er, self%csb)
                  deallocate(self%id_ias, self%lmask_ias, self%lq_ias, self%lx_ias)
               end if
            end if
            if (.not. allocated(self%x0)) then
               allocate(self%x0(n3), self%v0(n3), self%a0(n3), self%at(n3), self%csx(n3), self%csv(n3), self%xn(n3), &
                        self%vn(n3), self%xs(n3), self%vs(n3))
               allocate(self%g(n3, 0:6), self%b(n3, 0:6), self%e(n3, 0:6), self%br(n3, 0:6), self%er(n3, 0:6), &
                        self%csb(n3, 0:6))
               allocate(self%id_ias(npl + ntp), self%lmask_ias(npl + ntp), self%lq_ias(n3), self%lx_ias(n3))
            end if
            self%a0(:) = 0.0_DP
            self%at(:) = 0.0_DP
            self%csx(:) = 0.0_DP
            self%csv(:) = 0.0_DP
            self%g(:,:) = 0.0_DP
            self%b(:,:) = 0.0_DP
            self%e(:,:) = 0.0_DP
            self%br(:,:) = 0.0_DP
            self%er(:,:) = 0.0_DP
            self%csb(:,:) = 0.0_DP
            self%dt_last_done = 0.0_DP
            do i = 1, npl
               self%id_ias(i) = pl%id(i)
               self%lmask_ias(i) = pl%lmask(i)
            end do
            do i = 1, ntp
               self%id_ias(npl + i) = tp%id(i)
               self%lmask_ias(npl + i) = tp%lmask(i)
            end do
            self%npl_ias = npl
            self%ntp_ias = ntp
         end if

         do i = 1, npl
            k = NDIM * (i - 1)
            self%x0(k + 1:k + NDIM) = pl%rh(:, i)
            self%v0(k + 1:k + NDIM) = pl%vh(:, i)
         end do
         do i = 1, ntp
            k = NDIM * (npl + i - 1)
            self%x0(k + 1:k + NDIM) = tp%rh(:, i)
            self%v0(k + 1:k + NDIM) = tp%vh(:, i)
         end do
         ! The rotation of the bodies with an attitude, the change in the central body's spin angular momentum and its
         ! rotation phase are velocities; their positions are not used
         self%lq_ias(:) = .false.
         self%lx_ias(:) = .false.
         if (nrot > 0) then
            if (allocated(y)) then
               if (size(y) /= nrot) deallocate(y)
            end if
            if (.not. allocated(y)) allocate(y(nrot))
            call swiftest_rotation_ode_get(self, param, y)
            do k = 1, nrot
               if (y(k) /= self%v0(nb3 + k)) self%csv(nb3 + k) = 0.0_DP
            end do
            self%v0(nb3 + 1:nb3 + nrot) = y(:)
            self%x0(nb3 + 1:nb3 + nrot) = 0.0_DP
            self%csx(nb3 + 1:nb3 + nrot) = 0.0_DP
            do i = 0, npl
               o = self%rot_ode_offset(i)
               if (o >= 0) self%lq_ias(nb3 + o + 1:nb3 + o + 4) = .true.
            end do
            do i = 1, size(self%rot_ode_modes)
               o = self%rot_ode_modes(i)
               self%lx_ias(nb3 + o + 1:nb3 + o + 6) = .true.
            end do
         end if
         self%x0(n3 - NSPIN + 1:n3) = 0.0_DP
         self%v0(n3 - NSPIN + 1:n3 - 1) = cb%dL(:)
         self%v0(n3) = cb%rotphase_at(t)
         self%csx(n3 - NSPIN + 1:n3) = 0.0_DP
         self%csv(n3 - NSPIN + 1:n3) = 0.0_DP
      end associate

      return
   end subroutine ias15_step_load


   subroutine ias15_step_put(self, param, x, v, t, lspin, Icb)
      !! author: David A. Minton
      !!
      !! Puts the bodies at positions x with velocities v at time t. If the spin is integrated, sets the central body's spin
      !! from the change in its angular momentum, and its rotation phase at t, from the last components of v (the phase is
      !! then that which swiftest_drift_cb_rotphase_at returns for t). Sets the rotation of the bodies with an attitude
      !! (swiftest_rotation_ode_put). Bodies that are not integrated are left alone.
      implicit none
      ! Arguments
      class(ias15_nbody_system), target,     intent(inout) :: self
         !! IAS15 nbody system object
      class(swiftest_parameters),            intent(in)    :: param
         !! Current run configuration parameters
      real(DP), dimension(:),    contiguous, intent(in)    :: x
         !! Positions
      real(DP), dimension(:),    contiguous, intent(in)    :: v
         !! Velocities
      real(DP),                              intent(in)    :: t
         !! Time of the positions and velocities
      logical,                               intent(in)    :: lspin
         !! The central body's spin takes the torque of its non-spherical field
      real(DP),                              intent(in)    :: Icb
         !! Moment of inertia of the central body about its spin axis
      ! Internals
      integer(I4B) :: i, k, n3, nb3

      associate(cb => self%cb, pl => self%pl, tp => self%tp, npl => self%pl%nbody, ntp => self%tp%nbody)
         do i = 1, npl
            if (.not. pl%lmask(i)) cycle
            k = NDIM * (i - 1)
            pl%rh(:, i) = x(k + 1:k + NDIM)
            pl%vh(:, i) = v(k + 1:k + NDIM)
         end do
         do i = 1, ntp
            if (.not. tp%lmask(i)) cycle
            k = NDIM * (npl + i - 1)
            tp%rh(:, i) = x(k + 1:k + NDIM)
            tp%vh(:, i) = v(k + 1:k + NDIM)
         end do
         if (self%rot_ode_n > 0) then
            nb3 = NDIM * (npl + ntp)
            call swiftest_rotation_ode_put(self, param, t, v(nb3 + 1:nb3 + self%rot_ode_n))
         end if
         if (lspin) then
            n3 = size(v)
            cb%dL(:) = v(n3 - NSPIN + 1:n3 - 1)
            cb%rot(:) = cb%L0(:) * RAD2DEG / Icb + cb%dL(:) * RAD2DEG / Icb
            cb%rotphase = v(n3)
            cb%rotphase_t = t
         end if
      end associate

      return
   end subroutine ias15_step_put


   subroutine ias15_step_accel(self, param, t, a, lspin, lext, text, rrot)
      !! author: David A. Minton
      !!
      !! The accelerations of every body at time t, from where they are now (see swiftest_kick_accel_total_system), and the
      !! torque on the central body's spin, as the acceleration of its change in angular momentum, with the spin rate as
      !! that of its rotation phase. The torque is that of its non-spherical field on the massive bodies
      !! (swiftest_obl_cb_spin_torque) and that of the external perturbers on its figure (swiftest_ext_pert_torque_cb).
      !! The perturbers' torque text is also returned on its own, for the angular momentum ledger. The rates of the
      !! rotation of the bodies with an attitude follow it, and the forces of their figures are added to the bodies'
      !! (swiftest_rotation_ode_rates), with what they give the ledgers in rrot.
      implicit none
      ! Arguments
      class(ias15_nbody_system),  target,     intent(inout) :: self
         !! IAS15 nbody system object
      class(swiftest_parameters),             intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                               intent(in)    :: t
         !! Time of the accelerations
      real(DP), dimension(:),     contiguous, intent(out)   :: a
         !! Accelerations
      logical,                                intent(in)    :: lspin
         !! The central body's spin takes the torques on its figure
      logical,                                intent(out)   :: lext
         !! The external perturbers torque the central body's spin
      real(DP), dimension(NDIM),              intent(out)   :: text
         !! Torque of the perturbers on the central body's spin
      real(DP), dimension(ROT_ODE_NRATES),    intent(out)   :: rrot
         !! What the rotation gives the ledgers (swiftest_rotation_ode_rates)
      ! Internals
      integer(I4B) :: i, k, n3, nb3
      real(DP), dimension(NDIM) :: torque
      logical :: lactive

      call self%accel_total(param, t)
      lext = .false.
      text(:) = 0.0_DP
      rrot(:) = 0.0_DP
      associate(cb => self%cb, pl => self%pl, tp => self%tp, npl => self%pl%nbody, ntp => self%tp%nbody)
         n3 = size(a)
         nb3 = NDIM * (npl + ntp)
         if (self%rot_ode_n > 0) call swiftest_rotation_ode_rates(self, param, t, a(nb3 + 1:nb3 + self%rot_ode_n), rrot)
         do i = 1, npl
            k = NDIM * (i - 1)
            if (pl%lmask(i)) then
               a(k + 1:k + NDIM) = pl%ah(:, i)
            else
               a(k + 1:k + NDIM) = 0.0_DP
            end if
         end do
         do i = 1, ntp
            k = NDIM * (npl + i - 1)
            if (tp%lmask(i)) then
               a(k + 1:k + NDIM) = tp%ah(:, i)
            else
               a(k + 1:k + NDIM) = 0.0_DP
            end if
         end do
         a(n3 - NSPIN + 1:n3) = 0.0_DP
         if (lspin) then
            ! The rotation phase advances at the spin rate
            a(n3) = .mag. cb%rot(:)
            call swiftest_obl_cb_spin_torque(self, param, torque, lactive)
            if (.not. lactive) torque(:) = 0.0_DP
            call swiftest_ext_pert_torque_cb(self, param, t, cb%rotphase_at(t), text, lext)
            if (lext) then
               a(n3 - NSPIN + 1:n3 - 1) = torque(:) + text(:)
            else
               a(n3 - NSPIN + 1:n3 - 1) = torque(:)
            end if
         end if
      end associate

      return
   end subroutine ias15_step_accel


   pure subroutine ias15_step_ledger_rates(self, nrec, P, Lr)
      !! author: David A. Minton
      !!
      !! The power and torque of each recorded ledger acceleration (see swiftest_util_end_ledger_accel_system) at the
      !! bodies' current positions and velocities. The kinetic energy is that of the velocities relative to the barycenter,
      !! which moves with w = sum_j Gm_j v_j / GM_tot relative to the central body, so the power of process p is
      !! sum_i m_i (v_i - w) . a_{p,i}, and its torque about the barycenter c is sum_i m_i (r_i - c) x a_{p,i} (see
      !! swiftest_util_book_ledger_kick_system).
      implicit none
      ! Arguments
      class(ias15_nbody_system), target,     intent(in)  :: self
         !! IAS15 nbody system object
      integer(I4B),                          intent(in)  :: nrec
         !! Number of ledger accelerations
      real(DP), dimension(:),    contiguous, intent(out) :: P
         !! Power of each
      real(DP), dimension(:,:),  contiguous, intent(out) :: Lr
         !! Torque of each
      ! Internals
      integer(I4B) :: i, k
      real(DP) :: GMtot
      real(DP), dimension(NDIM) :: w, c

      P(:) = 0.0_DP
      Lr(:,:) = 0.0_DP
      associate(pl => self%pl, npl => self%pl%nbody)
         if (npl == 0) return
         GMtot = self%cb%Gmass
         w(:) = 0.0_DP
         c(:) = 0.0_DP
         do i = 1, npl
            if (.not. pl%lmask(i)) cycle
            GMtot = GMtot + pl%Gmass(i)
            w(:) = w(:) + pl%Gmass(i) * pl%vh(:, i)
            c(:) = c(:) + pl%Gmass(i) * pl%rh(:, i)
         end do
         w(:) = w(:) / GMtot
         c(:) = c(:) / GMtot
         do k = 1, min(nrec, size(self%ledger_accel))
            associate(rec => self%ledger_accel(k))
               if (rec%nbody /= npl) cycle
               do i = 1, npl
                  if (.not. pl%lmask(i)) cycle
                  P(k) = P(k) + pl%mass(i) * dot_product(pl%vh(:, i) - w(:), rec%ah(:, i))
                  Lr(:, k) = Lr(:, k) + pl%mass(i) * ((pl%rh(:, i) - c(:)) .cross. rec%ah(:, i))
               end do
               ! A field whose potential is part of the energy changes it only explicitly in time (see
               ! swiftest_util_set_ledger_rate_system)
               if (rec%lrate) P(k) = rec%rate
            end associate
         end do
      end associate

      return
   end subroutine ias15_step_ledger_rates


   pure subroutine ias15_step_predict(ratio, er, br, e, b)
      !! author: David A. Minton
      !!
      !! Ported from predict_next_step of REBOUND's integrator_ias15.c (Hanno Rein & Dave Spiegel; GPL-3)
      !!
      !! Predicts the coefficients b of the next sub-step from those of the last, br, for a next sub-step ratio times as
      !! long. The prediction made for the last sub-step, er, was off by br - er, and that
      !! correction is applied in advance. The new prediction is kept in e. Nothing is predicted if the sub-step grows by
      !! more than a factor RATIO_MAX.
      implicit none
      ! Arguments
      real(DP),                              intent(in)  :: ratio
         !! Length of the next sub-step over that of the last
      real(DP), dimension(:, 0:), contiguous, intent(in)  :: er
         !! Prediction made for the last sub-step
      real(DP), dimension(:, 0:), contiguous, intent(in)  :: br
         !! Coefficients of the last sub-step
      real(DP), dimension(:, 0:), contiguous, intent(out) :: e
         !! Prediction for the next sub-step
      real(DP), dimension(:, 0:), contiguous, intent(out) :: b
         !! Coefficients to start the next sub-step with
      ! Internals
      integer(I4B) :: k, j
      real(DP) :: q1, q2, q3, q4, q5, q6, q7
      real(DP), dimension(0:6) :: be

      if (ratio > RATIO_MAX) then
         e(:,:) = 0.0_DP
         b(:,:) = 0.0_DP
         return
      end if
      q1 = ratio
      q2 = q1 * q1
      q3 = q1 * q2
      q4 = q2 * q2
      q5 = q2 * q3
      q6 = q3 * q3
      q7 = q3 * q4
      do k = 1, size(b, 1)
         do j = 0, 6
            be(j) = br(k, j) - er(k, j)
         end do
         e(k, 0) = q1 * (br(k, 6) * 7.0_DP + br(k, 5) * 6.0_DP + br(k, 4) * 5.0_DP + br(k, 3) * 4.0_DP &
                       + br(k, 2) * 3.0_DP + br(k, 1) * 2.0_DP + br(k, 0))
         e(k, 1) = q2 * (br(k, 6) * 21.0_DP + br(k, 5) * 15.0_DP + br(k, 4) * 10.0_DP + br(k, 3) * 6.0_DP &
                       + br(k, 2) * 3.0_DP + br(k, 1))
         e(k, 2) = q3 * (br(k, 6) * 35.0_DP + br(k, 5) * 20.0_DP + br(k, 4) * 10.0_DP + br(k, 3) * 4.0_DP + br(k, 2))
         e(k, 3) = q4 * (br(k, 6) * 35.0_DP + br(k, 5) * 15.0_DP + br(k, 4) * 5.0_DP + br(k, 3))
         e(k, 4) = q5 * (br(k, 6) * 21.0_DP + br(k, 5) * 6.0_DP + br(k, 4))
         e(k, 5) = q6 * (br(k, 6) * 7.0_DP + br(k, 5))
         e(k, 6) = q7 * br(k, 6)
         do j = 0, 6
            b(k, j) = e(k, j) + be(j)
         end do
      end do

      return
   end subroutine ias15_step_predict


   elemental subroutine add_cs(p, csp, inp)
      !! author: David A. Minton
      !!
      !! Adds inp to p by compensated (Kahan) summation, keeping the round-off in csp
      !!
      !! Ported from add_cs of REBOUND's integrator_ias15.c (Hanno Rein & Dave Spiegel; GPL-3)
      implicit none
      ! Arguments
      real(DP), intent(inout) :: p
         !! Sum
      real(DP), intent(inout) :: csp
         !! Round-off of the sum
      real(DP), intent(in)    :: inp
         !! Value to add
      ! Internals
      real(DP) :: y, tt

      y = inp - csp
      tt = p + y
      csp = (tt - p) - y
      p = tt

      return
   end subroutine add_cs


   pure function sqrt7(a_in) result(x)
      !! author: David A. Minton
      !!
      !! Ported from sqrt7 of REBOUND's integrator_ias15.c (Hanno Rein & Dave Spiegel; GPL-3)
      !!
      !! The seventh root of a, by Newton's method, the same on every machine. Scaling keeps it accurate
      !! for arguments from 1e-14 to 1e8.
      implicit none
      ! Arguments
      real(DP), intent(in) :: a_in
         !! Argument
      ! Result
      real(DP) :: x
         !! Its seventh root
      ! Internals
      integer(I4B) :: k
      real(DP) :: a, scale, x6

      a = a_in
      scale = 1.0_DP
      do while ((a < 1.0e-7_DP) .and. (a > 0.0_DP) .and. ieee_is_normal(a))
         scale = scale * 0.1_DP
         a = a * 1.0e7_DP
      end do
      do while ((a > 1.0e2_DP) .and. ieee_is_normal(a))
         scale = scale * 10.0_DP
         a = a * 1.0e-7_DP
      end do
      x = 1.0_DP
      do k = 1, 20
         x6 = x * x * x * x * x * x
         x = x + (a / x6 - x) / 7.0_DP
      end do
      x = x * scale

      return
   end function sqrt7

end submodule s_ias15_step
