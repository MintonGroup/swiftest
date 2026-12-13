! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_gen
   !! author: David A. Minton
   !!
   !! Tracers generated during a run from a schedule (LIPAD_GEN_FILE), as a source of planetesimals or pebbles: for
   !! example the pebbles that form and drift in from the outer disk in the simulations of Kretke & Levison (2014) and
   !! Levison, Kretke & Duncan (2015).
   !!
   !! Each line of the file gives a time, the planetesimal radius of a tracer, and its heliocentric position and velocity,
   !! in system units; the times must not decrease, and lines starting with # are skipped. At the opening of each
   !! statistical block, every entry whose time has come joins the run as a tracer of mass LIPAD_GEN_MASS. The index of
   !! the next entry and the tracer mass are written to restart files (LIPAD_GEN_NEXT, LIPAD_GEN_MASS), so a restarted
   !! run generates the same tracers at the same times. The energy, angular momentum and mass the new tracers bring are
   !! booked in the ledger entry "tracer_generation".
   !!
   !! Adapted from Hal Levison's LIPAD routines io_init_gen, gen_part, gen_part1 and io_dump_gen (swift_lipadBC.f), with
   !! these differences:
   !!
   !! - LIPAD's file opens with the time and a flag that seeds its dust reservoir (dust_acc); here it holds only the
   !!   schedule.
   !! - LIPAD generates after each N-body step; here at the opening of the next statistical block, at most
   !!   LIPAD_NSTAT_RATIO - 1 steps later.
   !! - LIPAD stops generating for good at an entry with a time not above zero, and its restart file loses the last
   !!   entry when one is left; neither happens here.
   use swiftest
contains

   module subroutine lipad_gen_read_system(self, param)
      !! author: David A. Minton
      !!
      !! Reads the generation file and, unless LIPAD_GEN_MASS is given, sets the mass of a generated tracer to that of the
      !! last tracer of the initial conditions, or to just under the tracer limit GMTINY if there is none (LIPAD's
      !! mtracer). Keeps LIPAD_GEN_MASS and LIPAD_GEN_NEXT with the LIPAD_* keys, so that they are written to restart files.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: unit, ios, n, i
      character(len=1024) :: line
      real(DP) :: tv, rv
      real(DP), dimension(6) :: xv
      real(DP), dimension(:), allocatable :: tl, rl
      real(DP), dimension(:,:), allocatable :: xl
      character(STRMAX) :: val

      associate(lp => self%lipad_param)
         open(newunit=unit, file=trim(lp%gen_file), status="old", action="read", iostat=ios)
         if (ios /= 0) then
            write(*,*) "Cannot open LIPAD_GEN_FILE " // trim(lp%gen_file)
            call base_util_exit(FAILURE, param%display_unit)
         end if
         allocate(tl(64), rl(64), xl(6, 64))
         n = 0
         do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if ((len_trim(line) == 0) .or. (line(1:1) == "#")) cycle
            read(line, *, iostat=ios) tv, rv, xv(:)
            if (ios /= 0) then
               write(*,*) "Bad line in LIPAD_GEN_FILE: " // trim(line)
               call base_util_exit(FAILURE, param%display_unit)
            end if
            if ((n > 0) .and. (tv < tl(max(n, 1)))) then
               write(*,*) "The times in LIPAD_GEN_FILE must not decrease"
               call base_util_exit(FAILURE, param%display_unit)
            end if
            if (rv <= 0.0_DP) then
               write(*,*) "The planetesimal radii in LIPAD_GEN_FILE must be positive"
               call base_util_exit(FAILURE, param%display_unit)
            end if
            n = n + 1
            if (n > size(tl)) then
               tl = [tl, tl]
               rl = [rl, rl]
               xl = reshape([xl, xl], [6, 2 * size(xl, 2)])
            end if
            tl(n) = tv
            rl(n) = rv
            xl(:, n) = xv(:)
         end do
         close(unit)
         self%gen_t = tl(1:n)
         self%gen_radius_ps = rl(1:n)
         self%gen_rv = xl(:, 1:n)
         if ((lp%gen_next < 1) .or. (lp%gen_next > n + 1)) then
            write(*,*) "LIPAD_GEN_NEXT is outside LIPAD_GEN_FILE"
            call base_util_exit(FAILURE, param%display_unit)
         end if

         if (lp%gen_mass <= 0.0_DP) then
            lp%gen_mass = param%GMTINY / param%GU * (1.0_DP - 1.0e-8_DP)
            select type(pl => self%pl)
            class is (lipad_pl)
               do i = pl%nbody, 1, -1
                  if ((pl%status(i) /= INACTIVE) .and. (pl%lipad_class(i) == LIPAD_CLASS_TRACER)) then
                     lp%gen_mass = pl%mass(i)
                     exit
                  end if
               end do
            end select
         end if
         write(val, '(ES25.17E3)') lp%gen_mass
         call set_ext_param(param, "LIPAD_GEN_MASS", val)
         write(val, '(I0)') lp%gen_next
         call set_ext_param(param, "LIPAD_GEN_NEXT", val)
      end associate

      return
   end subroutine lipad_gen_read_system


   module subroutine lipad_gen_tracers_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Adds as tracers the entries of the generation file whose time is not after t (to within a millionth of a step),
      !! and books what they bring in the ledger entry "tracer_generation". A generated tracer has the planetesimal radius,
      !! position and velocity of its entry, the mass LIPAD_GEN_MASS, and the radius of a body of that mass at the
      !! planetesimal density (LIPAD's gen_part1).
      implicit none
      ! Arguments
      class(lipad_nbody_system),  intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      ! Internals
      integer(I4B) :: j, k, n, npl, id
      real(DP) :: E_before, GM_before, GM_after, m, rho
      real(DP), dimension(NDIM) :: L_before
      logical, dimension(:), allocatable :: lsource
      class(lipad_pl), allocatable :: adds
      character(STRMAX) :: val, newname
      character(len=*), parameter :: GENFMT = '("Gen",I0.8)'

      if (.not. allocated(self%gen_t)) return
      associate(lp => self%lipad_param, cb => self%cb)
         n = 0
         do j = lp%gen_next, size(self%gen_t)
            if (self%gen_t(j) > t + 1.0e-6_DP * param%dt) exit
            n = n + 1
         end do
         if (n == 0) return

         select type(pl => self%pl)
         class is (lipad_pl)
            npl = pl%nbody
            if (param%lenergy) then
               call self%get_energy_and_momentum(param)
               E_before = self%te
               L_before(:) = self%L_total(:)
            end if
            GM_before = sum(pl%Gmass(1:npl), pl%status(1:npl) /= INACTIVE)

            ! Each new tracer starts as a copy of an existing body, whose state is then replaced
            allocate(adds, mold=pl)
            call adds%setup(0, param)
            allocate(lsource(npl), source=.false.)
            lsource(1) = .true.
            m = lp%gen_mass
            rho = lp%density_ps
            do j = lp%gen_next, lp%gen_next + n - 1
               call adds%append(pl, lsource)
               k = adds%nbody
               adds%rh(:, k) = self%gen_rv(1:3, j)
               adds%vh(:, k) = self%gen_rv(4:6, j)
               ! Mass and radius as a restarted run derives them from G m
               adds%Gmass(k) = param%GU * m
               adds%mass(k) = adds%Gmass(k) / param%GU
               adds%density(k) = rho
               adds%radius(k) = (3 * adds%mass(k) / (4 * PI * rho))**THIRD
               ! The radius is derived back from the mass, as at start-up, so that a restarted run reads the same value
               adds%mass_ps(k) = 4 * PI * rho * self%gen_radius_ps(j)**3 / 3
               adds%radius_ps(k) = (3 * adds%mass_ps(k) / (4 * PI * rho))**THIRD
               adds%mass_ps_comp(k) = 0.0_DP
               adds%tstop(k) = LIPAD_TSTOP_NONE
               adds%lz_pending(k) = 0.0_DP
               adds%migr_count(k) = 0
               adds%migr_accel(k) = 0.0_DP
               if (size(adds%migr_dadt, 1) > 0) adds%migr_dadt(:, k) = 0.0_DP
               adds%emfrag_partner(k) = 0
               adds%emfrag_mass(k) = 0.0_DP
               adds%emfrag_radius_ps(k) = 0.0_DP
               adds%emfrag_q(k) = 0.0_DP
               if (param%lrotation) then
                  adds%rot(:, k) = 0.0_DP
                  adds%Ip(:, k) = 0.4_DP
               end if
               self%maxid = self%maxid + 1
               adds%id(k) = self%maxid
               adds%status(k) = ACTIVE
               write(newname, GENFMT) adds%id(k)
               call adds%info(k)%set_value(name=newname, status="ACTIVE", origin_type="Generated", origin_time=t, &
                                           origin_rh=adds%rh(:, k), origin_vh=adds%vh(:, k))
            end do
            lp%gen_next = lp%gen_next + n
            write(val, '(I0)') lp%gen_next
            call set_ext_param(param, "LIPAD_GEN_NEXT", val)

            if (allocated(self%pl_adds)) deallocate(self%pl_adds)
            allocate(self%pl_adds, source=adds)
            call pl%rearray(self, param)
            call self%pl_adds%setup(0, param)
            call pl%rh2rb(cb)
            call pl%vh2vb(cb)
            call pl%set_rhill(cb)
            call pl%classify(param, lp)
            self%lfield_current = .false.

            GM_after = sum(pl%Gmass(1:pl%nbody), pl%status(1:pl%nbody) /= INACTIVE)
            if (param%lenergy) then
               call self%get_energy_and_momentum(param)
               id = self%get_ledger_id("tracer_generation")
               call self%book_ledger(id, dE=self%te - E_before, dL=self%L_total(:) - L_before(:), dGM=GM_after - GM_before)
            end if
         end select
      end associate

      return
   end subroutine lipad_gen_tracers_system


   subroutine set_ext_param(param, name, val)
      !! Keeps a value with the LIPAD_* keys, so that it is written to restart files
      implicit none
      class(swiftest_parameters), intent(inout) :: param
      character(len=*),           intent(in)    :: name, val
      integer(I4B) :: k

      if (.not. allocated(param%ext_param_name)) allocate(param%ext_param_name(0), param%ext_param_value(0))
      do k = 1, size(param%ext_param_name)
         if (trim(adjustl(param%ext_param_name(k))) == name) then
            param%ext_param_value(k) = adjustl(val)
            return
         end if
      end do
      param%ext_param_name = [param%ext_param_name, [character(STRMAX) :: name]]
      param%ext_param_value = [param%ext_param_value, [character(STRMAX) :: adjustl(val)]]

      return
   end subroutine set_ext_param

end submodule s_lipad_gen
