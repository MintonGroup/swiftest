! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_pm
   !! author: David A. Minton
   !!
   !! Radial self-gravity of the tracer disk by the particle-mesh (PM) method (LIPAD_SELF_GRAVITY), as in LIPAD (Levison,
   !! Duncan & Thommes 2012, Section 2.2). Tracers do not attract one another, or sub-embryos, in the N-body integration,
   !! so without this term the disk has no gravity of its own. LIPAD includes it, at least crudely, to prevent the
   !! unphysical migration of embryos that a disk without self-gravity causes (Levison, Thommes & Duncan 2010).
   !!
   !! Only the radial force of an axisymmetric disk is included: the mass of the bodies is gathered on the annuli of the
   !! disk field, which are evenly spaced in ln r, the potential at the annulus centers is a convolution of the reduced
   !! surface density with a Green's function (lipad_kernel_pm_green), and the radial force is a centered difference of the
   !! interpolated potential at r / 1.01 and 1.01 r. The kernels are in lipad_kernels_pm.f90.
   !!
   !! Adapted from LIPAD routines pm_kick, getar_pm, and grid_init (swift_lipadBC.f).
   use swiftest
   implicit none

contains

   subroutine lipad_pm_setup(pm, disk, nphi)
      !! author: David A. Minton
      !!
      !! Builds the PM grid on the annuli of the disk field and computes the Green's function. With nphi = 0 the cells of
      !! the Green's function are as wide in azimuth as in ln r.
      !!
      !! Adapted from LIPAD routine grid_init (swift_lipadBC.f), which reads the grid and the Green's function from a file.
      implicit none
      ! Arguments
      type(lipad_pm_grid), intent(inout) :: pm
         !! Particle-mesh grid
      class(lipad_disk),   intent(in)    :: disk
         !! Disk field, whose annuli the grid uses
      integer(I4B),        intent(in)    :: nphi
         !! Cells around a ring, or 0
      ! Internals
      integer(I4B) :: n

      n = disk%nbin_r
      pm%n = n
      pm%uin = disk%ln_r_min
      pm%du = 1.0_DP / disk%dlnr_inv
      if (nphi > 0) then
         pm%nphi = nphi
      else
         pm%nphi = max(1, nint(TWOPI / pm%du))
      end if
      if (allocated(pm%ucent)) deallocate(pm%ucent)
      if (allocated(pm%po)) deallocate(pm%po)
      if (allocated(pm%scale)) deallocate(pm%scale)
      if (allocated(pm%sqrpoi)) deallocate(pm%sqrpoi)
      if (allocated(pm%gt)) deallocate(pm%gt)
      if (allocated(pm%pot_field)) deallocate(pm%pot_field)
      allocate(pm%ucent(0:n + 1), pm%po(n), pm%scale(n), pm%sqrpoi(n), pm%gt(0:n - 1), pm%pot_field(n))

      call lipad_kernel_pm_grid(pm%uin, pm%du, pm%ucent, pm%po, pm%scale, pm%sqrpoi)
      call lipad_kernel_pm_green(pm%du, pm%nphi, pm%gt)
      pm%pot_field(:) = 0.0_DP
      pm%lfield = .false.

      return
   end subroutine lipad_pm_setup


   module subroutine lipad_pm_kick_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Kicks tracers and sub-embryos with the radial self-gravity of the tracer disk over dt, and books the change in
      !! energy to the ledger entry "self_gravity". The force is radial, so the z component of the angular momentum is
      !! unchanged.
      !!
      !! As in LIPAD's pm_kick: sub-embryos feel the tracers, which do not attract them in the N-body integration, but not one
      !! another, which do. Tracers feel the tracers and the sub-embryos. A tracer is taken out of the annuli for its own
      !! force, then put at r / 1.01 and 1.01 r in turn, so that its own mass enters both potentials of the difference
      !! alike. Embryos neither feel nor exert this force. A body inside the center of the first annulus of the disk field
      !! or outside that of the last feels nothing. Bodies are classed by mass (as the Type I operator does), since the
      !! classes are brought up to date only later in the statistical step.
      !!
      !! The tracer-only potential is kept (pm%pot_field) for the mean flow of dynamical friction on tracers in the same
      !! statistical step.
      !!
      !! Differences from LIPAD: the force is evaluated from heliocentric positions, and kicks the heliocentric velocity,
      !! as the other statistical operators here do (LIPAD kicks the barycentric velocity); and LIPAD's Green's function is
      !! read from a file whose generating program is not among its sources, so it is computed here from Levison, Duncan &
      !! Thommes (2012), Equations 19 to 22, with cells around a ring as wide as the annuli unless LIPAD_SELF_GRAVITY_NPHI
      !! says otherwise.
      !!
      !! Adapted from LIPAD routine pm_kick (swift_lipadBC.f).
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Time interval over which the kick acts
      ! Internals
      integer(I4B) :: i, npl, n
      real(DP) :: rcyl, ar
      real(DP), dimension(:),   allocatable :: mb, pot_all, u
      real(DP), dimension(:,:), allocatable :: dv
      logical,  dimension(:),   allocatable :: ltracer, lsub, lkicked

      if (.not. self%lipad_param%lself_gravity) return
      if (dt <= 0.0_DP) return
      if (.not. allocated(self%disk)) return
      if (self%pm%n /= self%disk%nbin_r) call lipad_pm_setup(self%pm, self%disk, self%lipad_param%self_gravity_nphi)

      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         n = self%pm%n
         allocate(mb(n), pot_all(n))
         mb(:) = 0.0_DP
         if (npl == 0) then
            self%pm%pot_field(:) = 0.0_DP
            self%pm%lfield = .true.
            return
         end if
         allocate(u(npl), dv(NDIM, npl), ltracer(npl), lsub(npl), lkicked(npl))
         ltracer(1:npl) = (pl%status(1:npl) /= INACTIVE) .and. (pl%Gmass(1:npl) < param%GMTINY)
         lsub(1:npl) = (pl%status(1:npl) /= INACTIVE) .and. (pl%Gmass(1:npl) >= param%GMTINY) &
                       .and. (pl%Gmass(1:npl) < self%lipad_param%GMEMBRYO)
         dv(:, :) = 0.0_DP
         lkicked(:) = .false.
         u(:) = 0.0_DP

         ! The tracers, in order, so that the result does not depend on the number of threads
         do i = 1, npl
            if (.not. ltracer(i)) cycle
            rcyl = sqrt(pl%rh(1, i)**2 + pl%rh(2, i)**2)
            if (rcyl <= 0.0_DP) then
               ltracer(i) = .false.
               cycle
            end if
            u(i) = log(rcyl)
            call lipad_kernel_pm_deposit(1.0_DP, pl%Gmass(i), u(i), self%pm%uin, self%pm%du, self%pm%ucent, self%pm%scale, mb)
         end do
         call lipad_kernel_pm_potential(self%pm%gt, self%pm%sqrpoi, mb, self%pm%pot_field)
         self%pm%lfield = .true.

         associate(pm => self%pm)
            ! Sub-embryos feel the tracers
            !$omp parallel do default(shared) schedule(static) private(i, rcyl, ar)
            do i = 1, npl
               if (.not. lsub(i)) cycle
               rcyl = sqrt(pl%rh(1, i)**2 + pl%rh(2, i)**2)
               if ((rcyl < pm%po(1)) .or. (rcyl > pm%po(n))) cycle
               ar = lipad_kernel_pm_radial_accel(pl%rh(1, i), pl%rh(2, i), 0.0_DP, 0.0_DP, pm%uin, pm%du, pm%ucent, pm%scale, &
                                                 pm%sqrpoi, pm%gt, pm%pot_field)
               dv(1, i) = ar * pl%rh(1, i) / rcyl * dt
               dv(2, i) = ar * pl%rh(2, i) / rcyl * dt
               lkicked(i) = (dv(1, i) /= 0.0_DP) .or. (dv(2, i) /= 0.0_DP)
            end do
            !$omp end parallel do

            ! Tracers feel the tracers and the sub-embryos
            do i = 1, npl
               if (.not. lsub(i)) cycle
               rcyl = sqrt(pl%rh(1, i)**2 + pl%rh(2, i)**2)
               if (rcyl <= 0.0_DP) cycle
               call lipad_kernel_pm_deposit(1.0_DP, pl%Gmass(i), log(rcyl), pm%uin, pm%du, pm%ucent, pm%scale, mb)
            end do
            call lipad_kernel_pm_potential(pm%gt, pm%sqrpoi, mb, pot_all)

            !$omp parallel do default(shared) schedule(static) private(i, rcyl, ar)
            do i = 1, npl
               if (.not. ltracer(i)) cycle
               rcyl = sqrt(pl%rh(1, i)**2 + pl%rh(2, i)**2)
               if ((rcyl < pm%po(1)) .or. (rcyl > pm%po(n))) cycle
               ar = lipad_kernel_pm_radial_accel(pl%rh(1, i), pl%rh(2, i), pl%Gmass(i), u(i), pm%uin, pm%du, pm%ucent, pm%scale, &
                                                 pm%sqrpoi, pm%gt, pot_all)
               dv(1, i) = ar * pl%rh(1, i) / rcyl * dt
               dv(2, i) = ar * pl%rh(2, i) / rcyl * dt
               lkicked(i) = (dv(1, i) /= 0.0_DP) .or. (dv(2, i) /= 0.0_DP)
            end do
            !$omp end parallel do
         end associate

         call self%apply_kicks(param, dv, lkicked, "self_gravity")
      end select

      return
   end subroutine lipad_pm_kick_system


   pure module function lipad_pm_field_accel(pm, rcyl) result(ar)
      !! author: David A. Minton
      !!
      !! Radial acceleration at cylindrical radius rcyl from the tracers alone, as found by the last self-gravity kick, or
      !! zero off the grid or before any kick. LIPAD uses it to find the mean flow of the planetesimals,
      !! \( \sqrt{v_K^2 - a_r r} \), for dynamical friction on tracers.
      !!
      !! Adapted from LIPAD routine getar_pm (swift_lipadBC.f).
      implicit none
      ! Arguments
      type(lipad_pm_grid), intent(in) :: pm
         !! Particle-mesh grid, with the potential of the tracers
      real(DP),            intent(in) :: rcyl
         !! Cylindrical radius
      ! Result
      real(DP)                        :: ar
         !! Radial acceleration (negative inward)

      ar = 0.0_DP
      if (.not. pm%lfield) return
      if ((rcyl < pm%po(1)) .or. (rcyl > pm%po(pm%n))) return
      ar = lipad_kernel_pm_radial_accel(rcyl, 0.0_DP, 0.0_DP, 0.0_DP, pm%uin, pm%du, pm%ucent, pm%scale, pm%sqrpoi, pm%gt, &
                                        pm%pot_field)

      return
   end function lipad_pm_field_accel

end submodule s_lipad_pm
