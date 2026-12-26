! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (encounter) s_encounter_check
   use swiftest
   use omp_tuning, only: omp_tuning_nthreads

   type :: enc_bucket
      !! Lightweight dynamic per-body encounter bucket used during OpenMP broad-phase sweeps
      integer(I4B)                            :: n = 0
      integer(I4B)                            :: cap = 0
      integer(I4B), dimension(:), allocatable :: idx1
      integer(I4B), dimension(:), allocatable :: idx2
      logical,      dimension(:), allocatable :: lvdotr
   end type enc_bucket

contains

   module subroutine encounter_check_all_plpl(param, npl, r, v, renc, dt, nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Check for encounters between massive bodies. Choose between the standard triangular or the orbital-motion
      !! Sort & Sweep method based on user inputs.
      implicit none
      ! Arguments
      class(base_parameters),                  intent(inout) :: param
         !! Current Swiftest run configuration parameters
      integer(I4B),                            intent(in)    :: npl
         !! Total number of massive bodies
      real(DP),     dimension(:,:),            intent(in)    :: r
         !! Position vectors of massive bodies
      real(DP),     dimension(:,:),            intent(in)    :: v
         !! Velocity vectors of massive bodies
      real(DP),     dimension(:),              intent(in)    :: renc
         !! Critical radii of massive bodies that defines an encounter
      real(DP),                                intent(in)    :: dt
         !! Step size
      integer(I8B),                            intent(out)   :: nenc
         !! Total number of encounters
      integer(I4B), dimension(:), allocatable, intent(out)   :: index1
         !! List of indices for body 1 in each encounter
      integer(I4B), dimension(:), allocatable, intent(out)   :: index2
         !! List of indices for body 2 in each encounter
      logical,      dimension(:), allocatable, intent(out)   :: lvdotr
         !! Logical flag indicating the sign of v .dot. x

      nenc = 0_I8B
      if (npl <= 1) return

      if (param%lencounter_sas_plpl .and. npl > PLPL_BRUTE_THRESHOLD) then
         call encounter_check_all_sort_and_sweep_plpl(param%iloop, npl, r, v, renc, dt, nenc, index1, index2, lvdotr)
      else
         call encounter_check_all_triangular_plpl(npl, r, v, renc, dt, nenc, index1, index2, lvdotr)
      end if

      return
   end subroutine encounter_check_all_plpl


   module subroutine encounter_check_all_plplm(param, nplm, nplt, rplm, vplm, rplt, vplt, rencm, renct, dt, nenc, index1, index2, &
                                               lvdotr, GMcb)
      !! author: David A. Minton
      !!
      !! Check for encounters between fully interacting massive bodies and partially interacting massive bodies. Choose between the
      !! standard triangular or the two-tier Opik + Sort & Sweep method based on user inputs.
      implicit none
      ! Arguments
      class(base_parameters),                  intent(inout) :: param
         !! Current Swiftest run configuration parameters
      integer(I4B),                            intent(in)    :: nplm
         !! Total number of fully interacting massive bodies
      integer(I4B),                            intent(in)    :: nplt
         !! Total number of partially interacting massive bodies (GM < GMTINY)
      real(DP),     dimension(:,:),            intent(in)    :: rplm
         !! Position vectors of fully interacting massive bodies
      real(DP),     dimension(:,:),            intent(in)    :: vplm
         !! Velocity vectors of fully interacting massive bodies
      real(DP),     dimension(:,:),            intent(in)    :: rplt
         !! Position vectors of partially interacting massive bodies
      real(DP),     dimension(:,:),            intent(in)    :: vplt
         !! Velocity vectors of partially interacting massive bodies
      real(DP),     dimension(:),              intent(in)    :: rencm
         !! Critical radii of fully interacting massive bodies that defines an encounter
      real(DP),     dimension(:),              intent(in)    :: renct
         !! Critical radii of partially interacting massive bodies that defines an encounter
      real(DP),                                intent(in)    :: dt
         !! Step size
      integer(I8B),                            intent(out)   :: nenc
         !! Total number of encounters
      integer(I4B), dimension(:), allocatable, intent(out)   :: index1
         !! List of indices for body 1 in each encounter
      integer(I4B), dimension(:), allocatable, intent(out)   :: index2
         !! List of indices for body 2 in each encounter
      logical,      dimension(:), allocatable, intent(out)   :: lvdotr
         !! Logical flag indicating the sign of v .dot. x
      real(DP),                      optional, intent(in)    :: GMcb
         !! Optional central body G*mass
      ! Internals
      type(encounter_opik_cache), save        :: plplm_cache
      logical,      dimension(:), allocatable :: plmplt_lvdotr
         !! Logical flag indicating the sign of v .dot. x in the plm-plt group
      integer(I4B), dimension(:), allocatable :: plmplt_index1
         !! List of indices for body 1 in each encounter in the plm-plt group
      integer(I4B), dimension(:), allocatable :: plmplt_index2
         !! List of indices for body 2 in each encounter in the plm-plt group
      integer(I8B)                            :: plmplt_nenc
         !! Number of encounters of the plm-plt group
      integer(I8B), dimension(:), allocatable :: ind
      integer(I4B), dimension(:), allocatable :: itmp
      logical,      dimension(:), allocatable :: ltmp
      real(DP)                                :: gm_use

      nenc = 0_I8B
      if (nplm <= 0) return

      gm_use = 0.0_DP
      if (present(GMcb)) gm_use = GMcb

      ! Start with the plm-plm group
      call encounter_check_all_plpl(param, nplm, rplm, vplm, rencm, dt, nenc, index1, index2, lvdotr)

      if (nplt <= 0) return

      if (param%lencounter_sas_plpl .and. (int(nplm, kind=I8B) * int(nplt, kind=I8B) > DOUBLE_BRUTE_THRESHOLD)) then
         call encounter_check_all_sort_and_sweep_double(plplm_cache, param%iloop, nplm, nplt, &
                                                        rplm, vplm, rplt, vplt, rencm, renct, dt, gm_use, &
                                                        plmplt_nenc, plmplt_index1, plmplt_index2, plmplt_lvdotr)
      else
         call encounter_check_all_triangular_plplm(nplm, nplt, rplm, vplm, rplt, vplt, rencm, renct, dt, &
                                                   plmplt_nenc, plmplt_index1, plmplt_index2, plmplt_lvdotr)
      end if

      if (plmplt_nenc > 0_I8B) then ! Consolidate the two lists
         allocate(itmp(nenc + plmplt_nenc))
         if (nenc > 0_I8B) itmp(1_I8B:nenc) = index1(1_I8B:nenc)
         itmp(nenc + 1_I8B:nenc + plmplt_nenc) = plmplt_index1(1_I8B:plmplt_nenc)
         call move_alloc(itmp, index1)

         allocate(itmp(nenc + plmplt_nenc))
         if (nenc > 0_I8B) itmp(1_I8B:nenc) = index2(1_I8B:nenc)
         itmp(nenc + 1_I8B:nenc + plmplt_nenc) = plmplt_index2(1_I8B:plmplt_nenc) + nplm ! Shift back to natural range
         call move_alloc(itmp, index2)

         allocate(ltmp(nenc + plmplt_nenc))
         if (nenc > 0_I8B) ltmp(1_I8B:nenc) = lvdotr(1_I8B:nenc)
         ltmp(nenc + 1_I8B:nenc + plmplt_nenc) = plmplt_lvdotr(1_I8B:plmplt_nenc)
         call move_alloc(ltmp, lvdotr)

         nenc = nenc + plmplt_nenc

         call util_sort(index1, ind)
         call util_sort_rearrange(index1, ind, nenc)
         call util_sort_rearrange(index2, ind, nenc)
         call util_sort_rearrange(lvdotr, ind, nenc)
      end if

      return
   end subroutine encounter_check_all_plplm


   module subroutine encounter_check_all_pltp(param, npl, ntp, rpl, vpl, rtp, vtp, renc, dt, nenc, index1, index2, lvdotr, &
                                                  lbrute)
      !! author: David A. Minton
      !!
      !! Check for encounters between massive bodies and test particles. Choose between the standard triangular method and the
      !! radial sweep over the sorted massive bodies (encounter_check_all_sweep_pltp) based on user inputs.
      implicit none
      ! Arguments
      class(base_parameters),                  intent(inout) :: param
         !! Current Swiftest run configuration parameters
      integer(I4B),                            intent(in)    :: npl
         !! Total number of massive bodies
      integer(I4B),                            intent(in)    :: ntp
         !! Total number of test particles
      real(DP),     dimension(:,:),            intent(in)    :: rpl
         !! Position vectors of massive bodies
      real(DP),     dimension(:,:),            intent(in)    :: vpl
         !! Velocity vectors of massive bodies
      real(DP),     dimension(:,:),            intent(in)    :: rtp
         !! Position vectors of test particles
      real(DP),     dimension(:,:),            intent(in)    :: vtp
         !! Velocity vectors of test particles
      real(DP),     dimension(:),              intent(in)    :: renc
         !! Critical radii of massive bodies that defines an encounter
      real(DP),                                intent(in)    :: dt
         !! Step size
      integer(I8B),                            intent(out)   :: nenc
         !! Total number of encounters
      integer(I4B), dimension(:), allocatable, intent(out)   :: index1
         !! List of indices for body 1 in each encounter
      integer(I4B), dimension(:), allocatable, intent(out)   :: index2
         !! List of indices for body 2 in each encounter
      logical,      dimension(:), allocatable, intent(out)   :: lvdotr
         !! Logical flag indicating the sign of v .dot. x
      logical,                       optional, intent(in)    :: lbrute
         !! Check every pair directly (cheaper for a handful of test particles)
      ! Internals
      logical :: lsas

      nenc = 0_I8B
      if ((npl <= 0) .or. (ntp <= 0)) return

      lsas = param%lencounter_sas_pltp .and. (int(npl, kind=I8B) * int(ntp, kind=I8B) > DOUBLE_BRUTE_THRESHOLD)
      if (present(lbrute)) lsas = lsas .and. (.not. lbrute)
      if (lsas) then
         call encounter_check_all_sweep_pltp(npl, ntp, rpl, vpl, rtp, vtp, renc, dt, nenc, index1, index2, lvdotr)
      else
         call encounter_check_all_triangular_pltp(npl, ntp, rpl, vpl, rtp, vtp, renc, dt, nenc, index1, index2, lvdotr)
      end if

      return
   end subroutine encounter_check_all_pltp


   pure subroutine bucket_push(b, i1, i2, lv)
      !! author: David A. Minton
      !!
      !! Append a single encounter pair to a dynamic bucket, growing capacity exponentially as needed.
      implicit none
      type(enc_bucket), intent(inout) :: b
         !! Encounter bucket to append to
      integer(I4B),     intent(in)    :: i1, i2
         !! Indices of the two bodies in the encounter pair
      logical,          intent(in)    :: lv
         !! Logical flag indicating the sign of v .dot. x for the pair
      integer(I4B) :: newcap
      integer(I4B), dimension(:), allocatable :: itmp
      logical,      dimension(:), allocatable :: ltmp

      if (b%n >= b%cap) then
         newcap = max(8, 2 * b%cap)
         allocate(itmp(newcap))
         if (b%n > 0) itmp(1:b%n) = b%idx1(1:b%n)
         call move_alloc(itmp, b%idx1)

         allocate(itmp(newcap))
         if (b%n > 0) itmp(1:b%n) = b%idx2(1:b%n)
         call move_alloc(itmp, b%idx2)

         allocate(ltmp(newcap))
         if (b%n > 0) ltmp(1:b%n) = b%lvdotr(1:b%n)
         call move_alloc(ltmp, b%lvdotr)

         b%cap = newcap
      end if

      b%n = b%n + 1
      b%idx1(b%n) = i1
      b%idx2(b%n) = i2
      b%lvdotr(b%n) = lv

      return
   end subroutine bucket_push


   subroutine sort_pairs_canonical(nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Sort encounter pairs lexicographically by (index1, index2) so output ordering matches triangular loops bit-for-bit.
      implicit none
      integer(I8B),                            intent(in)    :: nenc
         !! Number of encounter pairs
      integer(I4B), dimension(:), allocatable, intent(inout) :: index1
         !! First body index of each pair (sorted in place)
      integer(I4B), dimension(:), allocatable, intent(inout) :: index2
         !! Second body index of each pair (sorted in place)
      logical,      dimension(:), allocatable, intent(inout) :: lvdotr
         !! Logical flag indicating the sign of v .dot. x of each pair (sorted in place)
      ! Internals
      integer(I8B) :: k, j, key_cur
      integer(I4B) :: i1_cur, i2_cur
      logical      :: lv_cur
      integer(I8B), dimension(:), allocatable :: key64, ind8

      if (nenc <= 1_I8B) return

      allocate(key64(nenc))
      do k = 1_I8B, nenc
         key64(k) = ior(ishft(int(index1(k), kind=I8B), 32), int(index2(k), kind=I8B))
      end do

      if (nenc <= 64_I8B) then
         do k = 2_I8B, nenc
            key_cur = key64(k)
            if (key_cur >= key64(k - 1_I8B)) cycle
            i1_cur = index1(k)
            i2_cur = index2(k)
            lv_cur = lvdotr(k)
            j = k - 1_I8B
            do while (j >= 1_I8B)
               if (key64(j) <= key_cur) exit
               key64(j + 1_I8B)  = key64(j)
               index1(j + 1_I8B) = index1(j)
               index2(j + 1_I8B) = index2(j)
               lvdotr(j + 1_I8B) = lvdotr(j)
               j = j - 1_I8B
            end do
            key64(j + 1_I8B)  = key_cur
            index1(j + 1_I8B) = i1_cur
            index2(j + 1_I8B) = i2_cur
            lvdotr(j + 1_I8B) = lv_cur
         end do
      else
         call util_sort(key64, ind8)
         call util_sort_rearrange(index1, ind8, nenc)
         call util_sort_rearrange(index2, ind8, nenc)
         call util_sort_rearrange(lvdotr, ind8, nenc)
      end if

      return
   end subroutine sort_pairs_canonical


   subroutine collapse_buckets(buckets, nbuckets, nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Collapse an array of per-body encounter buckets into flat canonically-sorted output arrays,
      !! and explicitly deallocate bucket components for portability across Fortran compilers.
      implicit none
      type(enc_bucket), dimension(:),              intent(inout) :: buckets
         !! Per-body encounter buckets (emptied on return)
      integer(I4B),                                intent(in)    :: nbuckets
         !! Number of buckets to collapse
      integer(I8B),                                intent(out)   :: nenc
         !! Total number of encounter pairs
      integer(I4B),     dimension(:), allocatable, intent(out)   :: index1
         !! First body index of each pair
      integer(I4B),     dimension(:), allocatable, intent(out)   :: index2
         !! Second body index of each pair
      logical,          dimension(:), allocatable, intent(out)   :: lvdotr
         !! Logical flag indicating the sign of v .dot. x of each pair
      ! Internals
      integer(I4B) :: i
      integer(I8B) :: j0, j1, ni

      nenc = 0_I8B
      do i = 1, nbuckets
         nenc = nenc + int(buckets(i)%n, kind=I8B)
      end do
      if (nenc > 0_I8B) then
         allocate(index1(nenc), index2(nenc), lvdotr(nenc))
         j0 = 1_I8B
         do i = 1, nbuckets
            ni = int(buckets(i)%n, kind=I8B)
            if (ni == 0_I8B) cycle
            j1 = j0 + ni - 1_I8B
            index1(j0:j1) = buckets(i)%idx1(1:buckets(i)%n)
            index2(j0:j1) = buckets(i)%idx2(1:buckets(i)%n)
            lvdotr(j0:j1) = buckets(i)%lvdotr(1:buckets(i)%n)
            j0 = j1 + 1_I8B
         end do

         call sort_pairs_canonical(nenc, index1, index2, lvdotr)
      end if

      do i = 1, size(buckets)
         if (allocated(buckets(i)%idx1))   deallocate(buckets(i)%idx1)
         if (allocated(buckets(i)%idx2))   deallocate(buckets(i)%idx2)
         if (allocated(buckets(i)%lvdotr)) deallocate(buckets(i)%lvdotr)
         buckets(i)%n = 0
         buckets(i)%cap = 0
      end do

      return
   end subroutine collapse_buckets


   pure subroutine compute_step_radial_aabb_one(x, y, z, vx, vy, vz, renc, dt, &
                                                rmin, rmax, xmin, xmax, ymin, ymax, zmin, zmax)
      !! author: David A. Minton
      !!
      !! Compute exact linear-step radial interval [rmin, rmax] and 3D step AABB for r(s) = r + s*v over s in [0, dt].
      !! Guaranteed conservative (zero false negatives) for any orbit (circular, eccentric, retrograde, parabolic, hyperbolic)
      !! and either sign of dt, with unit-invariant relative floating-point padding.
      implicit none
      real(DP), intent(in)  :: x, y, z, vx, vy, vz, renc, dt
         !! Position and velocity components, encounter radius, and step size
      real(DP), intent(out) :: rmin, rmax, xmin, xmax, ymin, ymax, zmin, zmax
         !! Padded radial interval and Cartesian bounding box of the step
      ! Internals
      real(DP) :: x1, y1, z1, r0_2, r1_2, r0, r1, r_lo, r_hi
      real(DP) :: v2, rv, rv_dt, v2_dt2, r_pad

      x1 = x + dt * vx
      y1 = y + dt * vy
      z1 = z + dt * vz

      r0_2 = x * x + y * y + z * z
      r1_2 = x1 * x1 + y1 * y1 + z1 * z1
      r0 = sqrt(r0_2)
      r1 = sqrt(r1_2)

      r_hi = max(r0, r1)
      v2 = vx * vx + vy * vy + vz * vz
      rv = x * vx + y * vy + z * vz
      rv_dt = rv * dt
      v2_dt2 = v2 * dt * dt

      if ((rv_dt < 0.0_DP) .and. (-rv_dt < v2_dt2) .and. (v2 > VSMALL)) then
         r_lo = sqrt(max(0.0_DP, r0_2 - (rv * rv) / v2))
      else
         r_lo = min(r0, r1)
      end if

      r_pad = renc + RSWEEP_PAD_REL * (renc + 3.0_DP * r_hi)

      rmin = r_lo - r_pad
      rmax = r_hi + r_pad
      xmin = min(x, x1) - r_pad
      xmax = max(x, x1) + r_pad
      ymin = min(y, y1) - r_pad
      ymax = max(y, y1) + r_pad
      zmin = min(z, z1) - r_pad
      zmax = max(z, z1) + r_pad

      return
   end subroutine compute_step_radial_aabb_one


   pure subroutine compute_step_radial2_only_one(x, y, z, vx, vy, vz, dt, rmin2, rmax2)
      !! author: David A. Minton
      !!
      !! Zero-sqrt linear-step squared radial interval [rmin2, rmax2] for zero-radius bodies along r(s) = r + s*v over [0, dt].
      implicit none
      real(DP), intent(in)  :: x, y, z, vx, vy, vz, dt
         !! Position and velocity components, and step size
      real(DP), intent(out) :: rmin2, rmax2
         !! Padded squared radial interval of the step
      ! Internals
      real(DP) :: x1, y1, z1, r0_2, r1_2, rlo_2, rhi_2
      real(DP) :: v2, rv, rv_dt, v2_dt2, rpad2

      x1 = x + dt * vx
      y1 = y + dt * vy
      z1 = z + dt * vz

      r0_2 = x * x + y * y + z * z
      r1_2 = x1 * x1 + y1 * y1 + z1 * z1
      rhi_2 = max(r0_2, r1_2)

      v2 = vx * vx + vy * vy + vz * vz
      rv = x * vx + y * vy + z * vz
      rv_dt = rv * dt
      v2_dt2 = v2 * dt * dt

      if ((rv_dt < 0.0_DP) .and. (-rv_dt < v2_dt2) .and. (v2 > VSMALL)) then
         rlo_2 = max(0.0_DP, r0_2 - (rv * rv) / v2)
      else
         rlo_2 = min(r0_2, r1_2)
      end if

      rpad2 = 8.0_DP * RSWEEP_PAD_REL * rhi_2
      rmin2 = max(0.0_DP, rlo_2 - rpad2)
      rmax2 = rhi_2 + rpad2

      return
   end subroutine compute_step_radial2_only_one


   pure subroutine compute_step_radial_only_one(x, y, z, vx, vy, vz, renc, dt, rmin, rmax)
      !! author: David A. Minton
      !!
      !! Compute exact linear-step radial interval [rmin, rmax] for r(s) = r + s*v over s in [0, dt].
      implicit none
      real(DP), intent(in)  :: x, y, z, vx, vy, vz, renc, dt
         !! Position and velocity components, encounter radius, and step size
      real(DP), intent(out) :: rmin, rmax
         !! Padded radial interval of the step
      ! Internals
      real(DP) :: x1, y1, z1, r0_2, r1_2, r0, r1, r_lo, r_hi
      real(DP) :: v2, rv, rv_dt, v2_dt2, r_pad

      x1 = x + dt * vx
      y1 = y + dt * vy
      z1 = z + dt * vz

      r0_2 = x * x + y * y + z * z
      r1_2 = x1 * x1 + y1 * y1 + z1 * z1
      r0 = sqrt(r0_2)
      r1 = sqrt(r1_2)

      r_hi = max(r0, r1)
      v2 = vx * vx + vy * vy + vz * vz
      rv = x * vx + y * vy + z * vz
      rv_dt = rv * dt
      v2_dt2 = v2 * dt * dt

      if ((rv_dt < 0.0_DP) .and. (-rv_dt < v2_dt2) .and. (v2 > VSMALL)) then
         r_lo = sqrt(max(0.0_DP, r0_2 - (rv * rv) / v2))
      else
         r_lo = min(r0, r1)
      end if

      r_pad = renc + RSWEEP_PAD_REL * (renc + 3.0_DP * r_hi)
      rmin = r_lo - r_pad
      rmax = r_hi + r_pad

      return
   end subroutine compute_step_radial_only_one


   pure subroutine compute_opik_skin_one(x, y, z, vx, vy, vz, renc, dt, GMcb, r_in2, r_out2, renc_c, q_lo, q_hi)
      !! author: David A. Minton
      !!
      !! Compute trig-free Opik [q, Q] Verlet-skin radial guard [r_in, r_out] and outer encounter envelope [q_lo, q_hi]
      !! for a single body. Automatically falls back to a tight local radial Verlet skin for hyperbolic, near-parabolic,
      !! very high eccentricity (e >= 0.92), or non-positive GMcb cases.
      implicit none
      real(DP), intent(in)  :: x, y, z, vx, vy, vz, renc, dt, GMcb
         !! Position and velocity components, encounter radius, step size, and central body $G M$
      real(DP), intent(out) :: r_in2, r_out2, renc_c, q_lo, q_hi
         !! Squared inner and outer skin radii, cached encounter radius, and outer encounter envelope [q_lo, q_hi]
      ! Internals
      real(DP) :: x1, y1, z1, r0_2, r1_2, r0, r1, v2, rv, rv_dt, v2_dt2
      real(DP) :: r_lo_now, r_hi_now, r_in, r_out, dr_now
      real(DP) :: alpha, alpha_r, hx, hy, hz, h2, e2, ecc, r_peri, r_aph
      real(DP) :: v_peri, chord_pad, sec_pad, r_pad

      x1 = x + dt * vx
      y1 = y + dt * vy
      z1 = z + dt * vz

      r0_2 = x * x + y * y + z * z
      r1_2 = x1 * x1 + y1 * y1 + z1 * z1
      r0 = sqrt(r0_2)
      r1 = sqrt(r1_2)

      v2 = vx * vx + vy * vy + vz * vz
      rv = x * vx + y * vy + z * vz
      rv_dt = rv * dt
      v2_dt2 = v2 * dt * dt

      r_hi_now = max(r0, r1)
      if ((rv_dt < 0.0_DP) .and. (-rv_dt < v2_dt2) .and. (v2 > VSMALL)) then
         r_lo_now = sqrt(max(0.0_DP, r0_2 - (rv * rv) / v2))
      else
         r_lo_now = min(r0, r1)
      end if

      if ((GMcb > 0.0_DP) .and. (r0 > VSMALL)) then
         alpha = 2.0_DP / r0 - v2 / GMcb
         alpha_r = alpha * r0
         if (alpha_r > 0.05_DP) then
            hx = y * vz - z * vy
            hy = z * vx - x * vz
            hz = x * vy - y * vx
            h2 = hx * hx + hy * hy + hz * hz
            e2 = max(0.0_DP, 1.0_DP - alpha * h2 / GMcb)
            ecc = sqrt(e2)
            if (ecc < 0.92_DP) then
               r_peri = (h2 / GMcb) / (1.0_DP + ecc)
               r_aph  = (1.0_DP + ecc) / alpha
               r_peri = min(r_peri, r_lo_now)
               r_aph  = max(r_aph,  r_hi_now)
               v_peri = sqrt(max(v2, GMcb * max(0.0_DP, 2.0_DP / max(r_peri, 1.0e-3_DP * r_aph) - alpha)))
               chord_pad = sqrt(r_aph * r_aph + (v_peri * abs(dt))**2) - r_aph
               sec_pad = 0.015_DP * (r_aph - r_peri) + 0.005_DP * r_aph
               r_in  = max(0.0_DP, r_peri - sec_pad)
               r_out = r_aph + max(sec_pad, 1.5_DP * chord_pad)
            else
               dr_now = max(r_hi_now - r_lo_now, 0.05_DP * r_hi_now)
               r_in  = max(0.0_DP, r_lo_now - 2.0_DP * dr_now)
               r_out = r_hi_now + 2.0_DP * dr_now
            end if
         else
            dr_now = max(r_hi_now - r_lo_now, 0.05_DP * r_hi_now)
            r_in  = max(0.0_DP, r_lo_now - 2.0_DP * dr_now)
            r_out = r_hi_now + 2.0_DP * dr_now
         end if
      else
         dr_now = max(r_hi_now - r_lo_now, 0.05_DP * r_hi_now)
         r_in  = max(0.0_DP, r_lo_now - 2.0_DP * dr_now)
         r_out = r_hi_now + 2.0_DP * dr_now
      end if

      ! Ensure fresh skin always strictly contains current step extrema even in degenerate zero-radius cases
      r_in  = min(r_in, r_lo_now)
      r_out = max(r_out, r_hi_now)

      r_in2  = r_in * r_in
      r_out2 = r_out * r_out
      if (renc > 0.0_DP) then
         renc_c = 1.02_DP * renc
      else
         renc_c = 0.0_DP
      end if

      r_pad = renc_c + RSWEEP_PAD_REL * (renc_c + r_out)
      q_lo = max(0.0_DP, r_in - r_pad)
      q_hi = r_out + r_pad

      return
   end subroutine compute_opik_skin_one


   pure logical function check_radial_guard_one(x, y, z, vx, vy, vz, renc, dt, r_in2, r_out2, renc_c) result(ltripped)
      !! author: David A. Minton
      !!
      !! Exact zero-sqrt, zero-division guard verifying that the entire linear segment r(s) = r + s*v over s in [0, dt]
      !! remains within the cached spherical shell [sqrt(r_in2), sqrt(r_out2)] and that renc <= renc_c.
      implicit none
      real(DP), intent(in) :: x, y, z, vx, vy, vz, renc, dt, r_in2, r_out2, renc_c
         !! Position and velocity components, encounter radius, step size, and cached squared skin radii and encounter radius
      real(DP) :: r2, v2, rv, rv_dt, v2_dt2, r1_2

      ltripped = .true.
      if (renc > renc_c) return

      r2 = x * x + y * y + z * z
      if (.not. (r2 <= r_out2)) return

      v2 = vx * vx + vy * vy + vz * vz
      rv = x * vx + y * vy + z * vz
      rv_dt = rv * dt
      v2_dt2 = v2 * dt * dt
      r1_2 = r2 + 2.0_DP * rv_dt + v2_dt2
      if (.not. (r1_2 <= r_out2)) return

      if (r_in2 > 0.0_DP) then
         if ((.not. (r2 >= r_in2)) .or. (.not. (r1_2 >= r_in2))) return
         if ((rv_dt < 0.0_DP) .and. (-rv_dt < v2_dt2)) then
            if (.not. ((r2 - r_in2) * v2 >= rv * rv)) return
         end if
      end if

      ltripped = .false.
      return
   end function check_radial_guard_one


   subroutine reuse_perm(perm, n)
      !! author: David A. Minton
      !!
      !! Keeps a sort permutation from the last call if it still has n entries, and otherwise starts it from the identity.
      !! Any permutation of 1..n is a valid start for sort_perm_adaptive; one close to the answer makes it fast.
      implicit none
      integer(I4B), dimension(:), allocatable, intent(inout) :: perm
         !! Sort permutation
      integer(I4B),                            intent(in)    :: n
         !! Number of entries
      ! Internals
      integer(I4B) :: k

      if (allocated(perm)) then
         if (size(perm) == n) return
         deallocate(perm)
      end if
      allocate(perm(n))
      perm(:) = [(k, k = 1, n)]

      return
   end subroutine reuse_perm


   subroutine sort_values_adaptive(val, perm)
      !! author: David A. Minton
      !!
      !! Sorts val into ascending order, starting from the order kept in perm from the last call (see reuse_perm and
      !! sort_perm_adaptive). The sorted values do not depend on the order the sort starts from, so this gives the same
      !! result as sorting val from scratch.
      implicit none
      real(DP),     dimension(:),              intent(inout) :: val
         !! Values to sort, in place
      integer(I4B), dimension(:), allocatable, intent(inout) :: perm
         !! Sort permutation kept between calls
      ! Internals
      integer(I4B) :: n

      n = size(val)
      call reuse_perm(perm, n)
      call sort_perm_adaptive(val, perm, n)
      val(:) = val(perm(:))

      return
   end subroutine sort_values_adaptive


   subroutine sort_perm_adaptive(key, perm, n)
      !! author: David A. Minton
      !!
      !! Sort permutation perm(1:n) in ascending order of key(perm(:)).
      !! Uses O(N) incremental insertion sort to exploit orbital temporal coherence, with an automatic fallback
      !! to O(N log N) quicksort if inversions exceed 16 * n.
      implicit none
      real(DP),     dimension(:),              intent(in)    :: key
         !! Sort keys
      integer(I4B), dimension(:), allocatable, intent(inout) :: perm
         !! Permutation of key indices, reordered in place
      integer(I4B),                            intent(in)    :: n
         !! Number of entries of perm to sort
      ! Internals
      integer(I4B) :: i, j, p
      integer(I8B) :: nswaps, max_swaps
      real(DP)     :: kp

      if (n <= 1) return

      max_swaps = 16_I8B * int(n, kind=I8B)
      nswaps = 0_I8B

      do i = 2, n
         p = perm(i)
         kp = key(p)
         if (kp >= key(perm(i - 1))) cycle
         j = i - 1
         do while (j >= 1)
            if (key(perm(j)) <= kp) exit
            perm(j + 1) = perm(j)
            j = j - 1
            nswaps = nswaps + 1_I8B
            if (nswaps > max_swaps) then
               perm(j + 1) = p
               call util_sort(key(1:n), perm)
               return
            end if
         end do
         perm(j + 1) = p
      end do

      return
   end subroutine sort_perm_adaptive


   subroutine rebuild_opik_crossings(cache)
      !! author: David A. Minton
      !!
      !! Partition group-2 bodies into "can encounter" (cross_idx2) vs "cannot encounter" using cached Opik [q_lo, q_hi]
      !! envelopes, and build per-planet CSR lists when sparse enough for Path A.
      !!
      !! Two closed intervals [a, b] and [c, d] with a <= b and c <= d are disjoint exactly when d < a or c > b. So the number
      !! of group-2 envelopes that overlap group-1 envelope i comes from binary searches of the group-2 lower and upper
      !! envelopes, each sorted on its own, and whether group-2 envelope j overlaps any group-1 envelope comes from a binary
      !! search of the group-1 envelopes sorted by lower envelope, with a running maximum of their upper envelopes. The
      !! overlapping pairs themselves (needed only for Path A) come from one sweep over the sorted envelope endpoints. This
      !! takes O((n1 + n2) log(n1 + n2) + cand_total) work instead of comparing all n1 * n2 pairs, and gives the same
      !! crossing set and the same CSR lists (each planet's list in ascending group-2 index) as the direct comparison. An
      !! envelope that is not a number overlaps nothing.
      implicit none
      type(encounter_opik_cache), intent(inout) :: cache
         !! Opik encounter cache
      ! Internals
      integer(I4B) :: nt, i, j, k, n1, n2, nv1, nv2, ncross
      integer(I8B) :: cand_total, pos
      logical      :: lsame_cross
      integer(I8B), dimension(cache%n1) :: ov_count, cur_pos
      logical,      dimension(cache%n2) :: lcan_enc
      integer(I4B), dimension(:), allocatable :: new_cross, iv1, iv2, ord1, pair_i, pair_j, byj_i
      integer(I8B), dimension(:), allocatable :: jcount
      real(DP),     dimension(:), allocatable :: lo1s, hi1max, lo2s, hi2s

      n1 = cache%n1
      n2 = cache%n2

      ! Envelopes that are numbers, with lower <= upper (always so for envelopes from compute_opik_skin_one)
      iv1 = pack([(i, i = 1, n1)], cache%q_lo1(1:n1) <= cache%q_hi1(1:n1))
      iv2 = pack([(j, j = 1, n2)], cache%q_lo2(1:n2) <= cache%q_hi2(1:n2))
      nv1 = size(iv1)
      nv2 = size(iv2)

      ov_count(:) = 0_I8B
      lcan_enc(:) = .false.

      if ((nv1 > 0) .and. (nv2 > 0)) then
         ! Number of group-2 envelopes overlapping each group-1 envelope: (lower <= q_hi1) - (upper < q_lo1)
         lo2s = cache%q_lo2(iv2)
         hi2s = cache%q_hi2(iv2)
         call sort_values_adaptive(lo2s, cache%perm_lo2)
         call sort_values_adaptive(hi2s, cache%perm_hi2)
         nt = 1 ! team size for this loop's work (1: serial)
         !$ nt = omp_tuning_nthreads(16_I8B * nv1)
         !$omp parallel do num_threads(nt) if(nt > 1) default(private) shared(cache, iv1, lo2s, hi2s, ov_count) &
         !$omp firstprivate(nv1) schedule(static)
         do k = 1, nv1
            i = iv1(k)
            ov_count(i) = int(count_le(lo2s, cache%q_hi1(i)) - count_lt(hi2s, cache%q_lo1(i)), kind=I8B)
         end do
         !$omp end parallel do

         ! A group-2 envelope overlaps some group-1 envelope if, among the group-1 envelopes whose lower envelope is at or
         ! below its upper envelope, the largest upper envelope reaches its lower envelope
         allocate(ord1(nv1))
         ord1(:) = [(k, k = 1, nv1)]
         lo1s = cache%q_lo1(iv1)
         call util_sort(lo1s, ord1)
         lo1s = lo1s(ord1)
         allocate(hi1max(nv1))
         hi1max(1) = cache%q_hi1(iv1(ord1(1)))
         do k = 2, nv1
            hi1max(k) = max(hi1max(k - 1), cache%q_hi1(iv1(ord1(k))))
         end do
         nt = 1 ! team size for this loop's work (1: serial)
         !$ nt = omp_tuning_nthreads(16_I8B * nv2)
         !$omp parallel do num_threads(nt) if(nt > 1) default(private) shared(cache, iv2, lo1s, hi1max, lcan_enc) &
         !$omp firstprivate(nv2) schedule(static)
         do k = 1, nv2
            j = iv2(k)
            i = count_le(lo1s, cache%q_hi2(j))
            if (i > 0) lcan_enc(j) = (hi1max(i) >= cache%q_lo2(j))
         end do
         !$omp end parallel do
      end if

      cand_total = sum(ov_count(:))
      cache%cand_total = cand_total
      ncross = count(lcan_enc(:))

      allocate(new_cross(ncross))
      k = 0
      do j = 1, n2
         if (lcan_enc(j)) then
            k = k + 1
            new_cross(k) = j
         end if
      end do

      ! Preserve persistent radial sort permutation for Path B if the set of crossing bodies did not change
      lsame_cross = .false.
      if ((ncross == cache%ncross) .and. allocated(cache%cross_idx2) .and. allocated(cache%perm_cross)) then
         if ((size(cache%cross_idx2) == ncross) .and. (size(cache%perm_cross) == ncross)) then
            lsame_cross = all(cache%cross_idx2(1:ncross) == new_cross(1:ncross))
         end if
      end if

      cache%ncross = ncross
      call move_alloc(new_cross, cache%cross_idx2)

      cache%luse_csr = (cand_total <= 6_I8B * int(ncross, kind=I8B) + 256_I8B) .and. (cand_total <= 200000_I8B)

      if (cache%luse_csr) then
         cache%lperm_valid = .false.
         if (allocated(cache%cand_offset)) then
            if (size(cache%cand_offset) /= n1 + 1) deallocate(cache%cand_offset)
         end if
         if (.not. allocated(cache%cand_offset)) allocate(cache%cand_offset(n1 + 1))

         cache%cand_offset(1) = 1_I8B
         do i = 1, n1
            cache%cand_offset(i + 1) = cache%cand_offset(i) + ov_count(i)
         end do

         if (allocated(cache%cand_idx2)) then
            if (size(cache%cand_idx2, kind=I8B) /= cand_total) deallocate(cache%cand_idx2)
         end if
         if (.not. allocated(cache%cand_idx2)) allocate(cache%cand_idx2(cand_total))

         if (cand_total > 0_I8B) then
            ! List the overlapping pairs, then place them group-2 index first so each planet's list is in ascending order
            call list_opik_overlaps(cache, iv1, iv2, cand_total, pair_i, pair_j)
            allocate(jcount(n2 + 1), byj_i(cand_total))
            jcount(:) = 0_I8B
            do pos = 1_I8B, cand_total
               jcount(pair_j(pos) + 1) = jcount(pair_j(pos) + 1) + 1_I8B
            end do
            jcount(1) = 1_I8B
            do j = 1, n2
               jcount(j + 1) = jcount(j + 1) + jcount(j)
            end do
            do pos = 1_I8B, cand_total
               j = pair_j(pos)
               byj_i(jcount(j)) = pair_i(pos)
               jcount(j) = jcount(j) + 1_I8B
            end do
            ! jcount(j) now points one past group-2 body j's run of pairs, which starts where body j - 1's run ends
            cur_pos(1:n1) = cache%cand_offset(1:n1)
            pos = 1_I8B
            do j = 1, n2
               do while (pos < jcount(j))
                  i = byj_i(pos)
                  cache%cand_idx2(cur_pos(i)) = j
                  cur_pos(i) = cur_pos(i) + 1_I8B
                  pos = pos + 1_I8B
               end do
            end do
         end if
      else
         if ((.not. lsame_cross) .or. (.not. cache%lperm_valid)) then
            if (allocated(cache%perm_cross)) deallocate(cache%perm_cross)
            allocate(cache%perm_cross(ncross))
            cache%perm_cross(:) = [(k, k = 1, ncross)]
            cache%lperm_valid = .false.
         end if
         if (allocated(cache%rmin_c)) then
            if (size(cache%rmin_c) /= ncross) then
               deallocate(cache%rmin_c, cache%rmax_c, cache%rmin_s, cache%rmax_s, cache%rmax_prefix, cache%orig_j_s)
            end if
         end if
         if (.not. allocated(cache%rmin_c)) then
            allocate(cache%rmin_c(ncross), cache%rmax_c(ncross), cache%rmin_s(ncross), &
                     cache%rmax_s(ncross), cache%rmax_prefix(ncross), cache%orig_j_s(ncross))
         end if
      end if

      return
   end subroutine rebuild_opik_crossings


   pure integer(I4B) function count_le(arr, x) result(n)
      !! author: David A. Minton
      !!
      !! Number of elements of the ascending array arr that are <= x (0 if x is not a number)
      implicit none
      real(DP), dimension(:), intent(in) :: arr
         !! Array sorted in ascending order
      real(DP),               intent(in) :: x
         !! Value to compare against
      integer(I4B) :: lo, hi, mid

      lo = 0
      hi = size(arr)
      if (.not. (x == x)) hi = 0
      ! Invariant: arr(1:lo) <= x and arr(hi+1:) > x
      do while (lo < hi)
         mid = lo + (hi - lo + 1) / 2
         if (arr(mid) <= x) then
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      n = lo
   end function count_le


   pure integer(I4B) function count_lt(arr, x) result(n)
      !! author: David A. Minton
      !!
      !! Number of elements of the ascending array arr that are < x (0 if x is not a number)
      implicit none
      real(DP), dimension(:), intent(in) :: arr
         !! Array sorted in ascending order
      real(DP),               intent(in) :: x
         !! Value to compare against
      integer(I4B) :: lo, hi, mid

      lo = 0
      hi = size(arr)
      if (.not. (x == x)) hi = 0
      ! Invariant: arr(1:lo) < x and arr(hi+1:) >= x
      do while (lo < hi)
         mid = lo + (hi - lo + 1) / 2
         if (arr(mid) < x) then
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      n = lo
   end function count_lt


   subroutine list_opik_overlaps(cache, iv1, iv2, npair, pair_i, pair_j)
      !! author: David A. Minton
      !!
      !! List every (group-1, group-2) pair whose cached Opik [q_lo, q_hi] envelopes overlap, by sweeping the sorted envelope
      !! endpoints and keeping linked lists of the envelopes open at the sweep position. An envelope's start is taken before
      !! any envelope's end at the same position, so envelopes that only touch count as overlapping, as in
      !! rebuild_opik_crossings. Each pair is found once, when the later of its two envelopes starts.
      implicit none
      type(encounter_opik_cache),              intent(inout) :: cache
         !! Opik encounter cache
      integer(I4B), dimension(:),              intent(in)  :: iv1, iv2
         !! Group-1 and group-2 bodies with valid envelopes
      integer(I8B),                            intent(in)  :: npair
         !! Number of overlapping pairs (from the counts in rebuild_opik_crossings)
      integer(I4B), dimension(:), allocatable, intent(out) :: pair_i, pair_j
         !! Group-1 and group-2 body indices of each overlapping pair
      ! Internals
      integer(I4B) :: nv1, nv2, ns, ks, ke, tag, i, j, head1, head2
      integer(I8B) :: np
      integer(I4B), dimension(:), allocatable :: tag_s, tag_e, ord_s, ord_e
      integer(I4B), dimension(cache%n1) :: next1, prev1
      integer(I4B), dimension(cache%n2) :: next2, prev2
      real(DP),     dimension(:), allocatable :: key_s, key_e

      nv1 = size(iv1)
      nv2 = size(iv2)
      ns = nv1 + nv2
      allocate(pair_i(npair), pair_j(npair))

      ! Tags: group-1 body i is +i, group-2 body j is -j
      tag_s = [iv1, -iv2]
      tag_e = tag_s
      key_s = [cache%q_lo1(iv1), cache%q_lo2(iv2)]
      key_e = [cache%q_hi1(iv1), cache%q_hi2(iv2)]
      call reuse_perm(cache%perm_start, ns)
      call reuse_perm(cache%perm_end, ns)
      call sort_perm_adaptive(key_s, cache%perm_start, ns)
      call sort_perm_adaptive(key_e, cache%perm_end, ns)
      ord_s = cache%perm_start
      ord_e = cache%perm_end

      head1 = 0
      head2 = 0
      np = 0_I8B
      ke = 1
      do ks = 1, ns
         ! Close every envelope that ends before this one starts
         do while (key_e(ord_e(ke)) < key_s(ord_s(ks)))
            tag = tag_e(ord_e(ke))
            if (tag > 0) then
               call list_unlink(tag, head1, next1, prev1)
            else
               call list_unlink(-tag, head2, next2, prev2)
            end if
            ke = ke + 1
         end do
         tag = tag_s(ord_s(ks))
         if (tag > 0) then
            i = tag
            j = head2
            do while (j > 0)
               np = np + 1_I8B
               if (np <= npair) then
                  pair_i(np) = i
                  pair_j(np) = j
               end if
               j = next2(j)
            end do
            call list_link(i, head1, next1, prev1)
         else
            j = -tag
            i = head1
            do while (i > 0)
               np = np + 1_I8B
               if (np <= npair) then
                  pair_i(np) = i
                  pair_j(np) = j
               end if
               i = next1(i)
            end do
            call list_link(j, head2, next2, prev2)
         end if
      end do

      if (np /= npair) error stop "list_opik_overlaps: overlap count does not match the counts from binary search"

      return

   contains

      pure subroutine list_link(n, head, next, prev)
         !! author: David A. Minton
         !!
         !! Insert entry `n` at the head of a doubly linked list
         implicit none
         ! Arguments
         integer(I4B),               intent(in)    :: n    !! Entry to insert
         integer(I4B),               intent(inout) :: head !! First entry of the list, 0 if empty
         integer(I4B), dimension(:), intent(inout) :: next !! Next entry of each entry, 0 at the end
         integer(I4B), dimension(:), intent(inout) :: prev !! Previous entry of each entry, 0 at the head
         next(n) = head
         prev(n) = 0
         if (head > 0) prev(head) = n
         head = n
      end subroutine list_link

      pure subroutine list_unlink(n, head, next, prev)
         !! author: David A. Minton
         !!
         !! Remove entry `n` from a doubly linked list
         implicit none
         ! Arguments
         integer(I4B),               intent(in)    :: n    !! Entry to remove
         integer(I4B),               intent(inout) :: head !! First entry of the list, 0 if empty
         integer(I4B), dimension(:), intent(inout) :: next !! Next entry of each entry, 0 at the end
         integer(I4B), dimension(:), intent(inout) :: prev !! Previous entry of each entry, 0 at the head
         if (prev(n) > 0) then
            next(prev(n)) = next(n)
         else
            head = next(n)
         end if
         if (next(n) > 0) prev(next(n)) = prev(n)
      end subroutine list_unlink

   end subroutine list_opik_overlaps


   subroutine encounter_check_all_sort_and_sweep_plpl(iloop, npl, r, v, renc, dt, nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Exact step-safe 1D radial sort-and-sweep with inline 3D step-AABB filtering for massive-body pairs.
      !! Exploits orbital radial coherence via persistent incremental insertion sort and performs a strictly-forward
      !! sweep (zero duplicates, canonical (index1, index2) ordering).
      implicit none
      ! Arguments
      integer(I8B),                            intent(in)  :: iloop
         !! Current simulation step index
      integer(I4B),                            intent(in)  :: npl
         !! Total number of massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: r
         !! Position vectors of massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: v
         !! Velocity vectors of massive bodies
      real(DP),     dimension(:),              intent(in)  :: renc
         !! Critical radii of massive bodies that defines an encounter
      real(DP),                                intent(in)  :: dt
         !! Step size
      integer(I8B),                            intent(out) :: nenc
         !! Total number of encounters
      integer(I4B), dimension(:), allocatable, intent(out) :: index1
         !! List of indices for body 1 in each encounter
      integer(I4B), dimension(:), allocatable, intent(out) :: index2
         !! List of indices for body 2 in each encounter
      logical,      dimension(:), allocatable, intent(out) :: lvdotr
         !! Logical flag indicating the sign of v .dot. x
      ! Internals
      integer(I4B) :: nt
      type(encounter_plpl_cache), save :: cache
      integer(I4B) :: i, j, k, p, pi, pj
      real(DP)     :: rmaxi, xmini, xmaxi, ymini, ymaxi, zmini, zmaxi
      real(DP)     :: xi, yi, zi, vxi, vyi, vzi, renci
      logical      :: lenc_ij, lvdotr_ij
      real(DP), dimension(npl) :: rmin, rmax, xmin, xmax, ymin, ymax, zmin, zmax
      real(DP), dimension(npl) :: rmins, rmaxs, xmins, xmaxs, ymins, ymaxs, zmins, zmaxs
      real(DP), dimension(npl) :: xs, ys, zs, vxs, vys, vzs, rencs
      type(enc_bucket), dimension(:), allocatable :: buckets

      nenc = 0_I8B
      if (npl <= 1) return

      allocate(buckets(npl - 1))
      do i = 1, npl - 1
         buckets(i)%n = 0
         buckets(i)%cap = 0
      end do

      ! Step 1: Compute exact step-safe radial intervals and 3D step AABBs
      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(2_I8B * npl)
      !$omp parallel do num_threads(nt) if(nt > 1) default(private) shared(r, v, renc, rmin, rmax, xmin, xmax, ymin, ymax, zmin, zmax) &
      !$omp firstprivate(npl, dt) schedule(static)
      do i = 1, npl
         call compute_step_radial_aabb_one(r(1, i), r(2, i), r(3, i), v(1, i), v(2, i), v(3, i), renc(i), dt, &
                                           rmin(i), rmax(i), xmin(i), xmax(i), ymin(i), ymax(i), zmin(i), zmax(i))
      end do
      !$omp end parallel do

      ! Step 2: Update persistent radial permutation
      if ((.not. allocated(cache%perm)) .or. (cache%n /= npl) .or. (iloop < cache%last_iloop)) then
         if (allocated(cache%perm)) deallocate(cache%perm)
         allocate(cache%perm(npl))
         cache%perm(:) = [(i, i = 1, npl)]
         cache%n = npl
         call util_sort(rmin, cache%perm)
      else
         call sort_perm_adaptive(rmin, cache%perm, npl)
      end if
      cache%last_iloop = iloop

      ! Step 3: Gather compact SoA arrays in sorted radial order
      do k = 1, npl
         p = cache%perm(k)
         rmins(k) = rmin(p)
         rmaxs(k) = rmax(p)
         xmins(k) = xmin(p)
         xmaxs(k) = xmax(p)
         ymins(k) = ymin(p)
         ymaxs(k) = ymax(p)
         zmins(k) = zmin(p)
         zmaxs(k) = zmax(p)
         xs(k)    = r(1, p)
         ys(k)    = r(2, p)
         zs(k)    = r(3, p)
         vxs(k)   = v(1, p)
         vys(k)   = v(2, p)
         vzs(k)   = v(3, p)
         rencs(k) = renc(p)
      end do

      ! Step 4: Strictly-forward sweep (zero duplicates) with inline 3D step-AABB rejection
      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(4_I8B * npl)
      !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(guided) &
      !$omp shared(rmins, rmaxs, xmins, xmaxs, ymins, ymaxs, zmins, zmaxs, xs, ys, zs, vxs, vys, vzs, rencs, cache, buckets) &
      !$omp firstprivate(npl, dt)
      do i = 1, npl - 1
         rmaxi = rmaxs(i)
         xmini = xmins(i); xmaxi = xmaxs(i)
         ymini = ymins(i); ymaxi = ymaxs(i)
         zmini = zmins(i); zmaxi = zmaxs(i)
         xi    = xs(i);    yi    = ys(i);    zi  = zs(i)
         vxi   = vxs(i);   vyi   = vys(i);   vzi = vzs(i)
         renci = rencs(i)
         pi    = cache%perm(i)
         do j = i + 1, npl
            if (rmins(j) > rmaxi) exit
            if ((xmins(j) > xmaxi) .or. (xmaxs(j) < xmini)) cycle
            if ((ymins(j) > ymaxi) .or. (ymaxs(j) < ymini)) cycle
            if ((zmins(j) > zmaxi) .or. (zmaxs(j) < zmini)) cycle
            call encounter_check_one(xs(j) - xi, ys(j) - yi, zs(j) - zi, &
                                     vxs(j) - vxi, vys(j) - vyi, vzs(j) - vzi, &
                                     renci + rencs(j), dt, lenc_ij, lvdotr_ij)
            if (lenc_ij) then
               pj = cache%perm(j)
               if (pi < pj) then
                  call bucket_push(buckets(i), pi, pj, lvdotr_ij)
               else
                  call bucket_push(buckets(i), pj, pi, lvdotr_ij)
               end if
            end if
         end do
      end do
      !$omp end parallel do

      call collapse_buckets(buckets, npl - 1, nenc, index1, index2, lvdotr)
      deallocate(buckets)

      return
   end subroutine encounter_check_all_sort_and_sweep_plpl


   subroutine encounter_check_all_sort_and_sweep_double(cache, iloop, n1, n2, r1, v1, r2, v2, renc1, renc2, &
                                                        dt, GMcb, nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Two-tier orbital-motion broad-phase for plm-plt encounter checks:
      !!   Tier 1: Trig-free Opik [q, Q] Verlet-skin separation with zero-sqrt exact linear-step radial guard.
      !!           Non-crossing bodies are pruned before any narrow-phase work.
      !!   Tier 2: Adaptive dispatch on the crossing subset only:
      !!           - Path A (sparse crossings): per-planet Opik CSR scan + inline 3D step AABB check.
      !!           - Path B (dense multi-embryo crossings): persistent radial sort + prefix-max binary search + 3D AABB.
      implicit none
      ! Arguments
      type(encounter_opik_cache),              intent(inout) :: cache
         !! Persistent Opik Verlet-skin cache (separate instance per caller group)
      integer(I8B),                            intent(in)    :: iloop
         !! Current simulation step index
      integer(I4B),                            intent(in)    :: n1
         !! Number of group-1 bodies (fully interacting embryos)
      integer(I4B),                            intent(in)    :: n2
         !! Number of group-2 bodies (planetesimals)
      real(DP),     dimension(:,:),            intent(in)    :: r1, v1
         !! Positions and velocities of group-1 bodies
      real(DP),     dimension(:,:),            intent(in)    :: r2, v2
         !! Positions and velocities of group-2 bodies
      real(DP),     dimension(:),              intent(in)    :: renc1
         !! Critical encounter radii of group-1 bodies
      real(DP),     dimension(:),              intent(in)    :: renc2
         !! Critical encounter radii of group-2 bodies
      real(DP),                                intent(in)    :: dt
         !! Step size
      real(DP),                                intent(in)    :: GMcb
         !! Central body G*mass (<= 0 falls back to local radial Verlet skins)
      integer(I8B),                            intent(out)   :: nenc
         !! Total number of encounters
      integer(I4B), dimension(:), allocatable, intent(out)   :: index1
         !! List of indices for body 1 in each encounter
      integer(I4B), dimension(:), allocatable, intent(out)   :: index2
         !! List of indices for body 2 in each encounter
      logical,      dimension(:), allocatable, intent(out)   :: lvdotr
         !! Logical flag indicating the sign of v .dot. x
      ! Internals
      integer(I4B) :: nt
      integer(I4B) :: i, j, k, m, p, lo, hi, mid, k_lo, k_hi
      integer(I8B) :: ck, ck0, ck1
      logical      :: lfull_rebuild, lrebuild_csr, lany_p1_changed, lany_p2_changed, ltrip, lenc_ij, lvdotr_ij
      real(DP)     :: r2_renc, px, py, pz, pvx, pvy, pvz, prenc
      real(DP)     :: pxmin, pxmax, pymin, pymax, pzmin, pzmax, prmin, prmax
      real(DP)     :: x0, y0, z0, x1, y1, z1, pad_j
      logical,          dimension(n2) :: ltripped
      real(DP),         dimension(n1) :: p_rmin, p_rmax, p_xmin, p_xmax, p_ymin, p_ymax, p_zmin, p_zmax
      type(enc_bucket), dimension(:), allocatable :: buckets

      nenc = 0_I8B
      if ((n1 <= 0) .or. (n2 <= 0)) return

      ! Tier 1: Validate or initialize Opik [q, Q] Verlet skins
      ! Note: cached skins do not depend on dt because check_radial_guard_one validates the exact
      ! current-step segment r(s) = r + s*v over [0, dt] on every call (avoiding rebuilds on RMVS substeps).
      lfull_rebuild = (.not. cache%linitialized) .or. (cache%n1 /= n1) .or. (cache%n2 /= n2) .or. &
                      (abs(GMcb - cache%gmcb) > 0.0_DP) .or. (iloop < cache%last_iloop)

      if (lfull_rebuild) then
         call cache%dealloc()
         cache%linitialized = .true.
         cache%n1   = n1
         cache%n2   = n2
         cache%dt   = dt
         cache%gmcb = GMcb

         allocate(cache%r_in2_1(n1), cache%r_out2_1(n1), cache%renc_c1(n1), cache%q_lo1(n1), cache%q_hi1(n1))
         allocate(cache%r_in2_2(n2), cache%r_out2_2(n2), cache%renc_c2(n2), cache%q_lo2(n2), cache%q_hi2(n2))

         do i = 1, n1
            call compute_opik_skin_one(r1(1, i), r1(2, i), r1(3, i), v1(1, i), v1(2, i), v1(3, i), renc1(i), dt, GMcb, &
                                       cache%r_in2_1(i), cache%r_out2_1(i), cache%renc_c1(i), cache%q_lo1(i), cache%q_hi1(i))
         end do

         nt = 1 ! team size for this loop's work (1: serial)
         !$ nt = omp_tuning_nthreads(4_I8B * n2)
         !$omp parallel do num_threads(nt) if(nt > 1) default(private) shared(r2, v2, renc2, cache) &
         !$omp firstprivate(n2, dt, GMcb) schedule(static)
         do j = 1, n2
            r2_renc = renc2(j)
            call compute_opik_skin_one(r2(1, j), r2(2, j), r2(3, j), v2(1, j), v2(2, j), v2(3, j), r2_renc, dt, GMcb, &
                                       cache%r_in2_2(j), cache%r_out2_2(j), cache%renc_c2(j), cache%q_lo2(j), cache%q_hi2(j))
         end do
         !$omp end parallel do

         lrebuild_csr = .true.
      else
         lany_p1_changed = .false.
         do i = 1, n1
            if (check_radial_guard_one(r1(1, i), r1(2, i), r1(3, i), v1(1, i), v1(2, i), v1(3, i), renc1(i), dt, &
                                       cache%r_in2_1(i), cache%r_out2_1(i), cache%renc_c1(i))) then
               call compute_opik_skin_one(r1(1, i), r1(2, i), r1(3, i), v1(1, i), v1(2, i), v1(3, i), renc1(i), dt, GMcb, &
                                          cache%r_in2_1(i), cache%r_out2_1(i), cache%renc_c1(i), cache%q_lo1(i), cache%q_hi1(i))
               lany_p1_changed = .true.
            end if
         end do

         lany_p2_changed = .false.
         nt = 1 ! team size for this loop's work (1: serial)
         !$ nt = omp_tuning_nthreads(int(n2, I8B))
         !$omp parallel do num_threads(nt) if(nt > 1) default(private) shared(r2, v2, renc2, cache, ltripped) &
         !$omp firstprivate(n2, dt) reduction(.or.:lany_p2_changed) schedule(static)
         do j = 1, n2
            r2_renc = renc2(j)
            ltrip = check_radial_guard_one(r2(1, j), r2(2, j), r2(3, j), v2(1, j), v2(2, j), v2(3, j), r2_renc, dt, &
                                           cache%r_in2_2(j), cache%r_out2_2(j), cache%renc_c2(j))
            ltripped(j) = ltrip
            if (ltrip) lany_p2_changed = .true.
         end do
         !$omp end parallel do

         if (lany_p2_changed) then
            do j = 1, n2
               if (.not. ltripped(j)) cycle
               r2_renc = renc2(j)
               call compute_opik_skin_one(r2(1, j), r2(2, j), r2(3, j), v2(1, j), v2(2, j), v2(3, j), r2_renc, dt, GMcb, &
                                          cache%r_in2_2(j), cache%r_out2_2(j), cache%renc_c2(j), cache%q_lo2(j), cache%q_hi2(j))
            end do
         end if

         lrebuild_csr = lany_p1_changed .or. lany_p2_changed
      end if

      cache%last_iloop = iloop

      if (lrebuild_csr) call rebuild_opik_crossings(cache)

      m = cache%ncross
      if (m == 0) return

      ! Exact step radial interval + 3D step AABB for group-1 bodies
      do i = 1, n1
         call compute_step_radial_aabb_one(r1(1, i), r1(2, i), r1(3, i), v1(1, i), v1(2, i), v1(3, i), renc1(i), dt, &
                                           p_rmin(i), p_rmax(i), p_xmin(i), p_xmax(i), p_ymin(i), p_ymax(i), p_zmin(i), p_zmax(i))
      end do

      allocate(buckets(n1))
      do i = 1, n1
         buckets(i)%n = 0
         buckets(i)%cap = 0
      end do

      ! Tier 2: Narrow-phase on crossing bodies only
      if (cache%luse_csr) then
         ! Path A: Per-planet CSR scan with early-exit inline 3D step-AABB check
         nt = 1 ! team size for this loop's work (1: serial)
         !$ nt = omp_tuning_nthreads(2_I8B * (cache%cand_offset(n1 + 1) - 1_I8B))
         !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(dynamic, 1) &
         !$omp shared(r1, v1, r2, v2, renc1, renc2, p_xmin, p_xmax, p_ymin, p_ymax, p_zmin, p_zmax, cache, buckets) &
         !$omp firstprivate(n1, dt)
         do i = 1, n1
            ck0 = cache%cand_offset(i)
            ck1 = cache%cand_offset(i + 1) - 1_I8B
            if (ck1 < ck0) cycle

            px    = r1(1, i); py  = r1(2, i); pz  = r1(3, i)
            pvx   = v1(1, i); pvy = v1(2, i); pvz = v1(3, i)
            prenc = renc1(i)
            pxmin = p_xmin(i); pxmax = p_xmax(i)
            pymin = p_ymin(i); pymax = p_ymax(i)
            pzmin = p_zmin(i); pzmax = p_zmax(i)

            do ck = ck0, ck1
               j = cache%cand_idx2(ck)
               r2_renc = renc2(j)
               x0 = r2(1, j); x1 = x0 + dt * v2(1, j)
               pad_j = r2_renc + RSWEEP_PAD_REL * (r2_renc + abs(x0) + abs(x1))
               if ((min(x0, x1) - pad_j > pxmax) .or. (max(x0, x1) + pad_j < pxmin)) cycle
               y0 = r2(2, j); y1 = y0 + dt * v2(2, j)
               pad_j = r2_renc + RSWEEP_PAD_REL * (r2_renc + abs(y0) + abs(y1))
               if ((min(y0, y1) - pad_j > pymax) .or. (max(y0, y1) + pad_j < pymin)) cycle
               z0 = r2(3, j); z1 = z0 + dt * v2(3, j)
               pad_j = r2_renc + RSWEEP_PAD_REL * (r2_renc + abs(z0) + abs(z1))
               if ((min(z0, z1) - pad_j > pzmax) .or. (max(z0, z1) + pad_j < pzmin)) cycle
               call encounter_check_one(x0 - px, y0 - py, z0 - pz, &
                                        v2(1, j) - pvx, v2(2, j) - pvy, v2(3, j) - pvz, &
                                        prenc + r2_renc, dt, lenc_ij, lvdotr_ij)
               if (lenc_ij) call bucket_push(buckets(i), i, j, lvdotr_ij)
            end do
         end do
         !$omp end parallel do
      else
         ! Path B: Exact step radial sort + monotonic prefix-max binary search on the crossing subset
         ! Uses persistent cache scratch buffers (zero per-step heap allocations) and inline early-exit 3D AABB
         nt = 1 ! team size for this loop's work (1: serial)
         !$ nt = omp_tuning_nthreads(2_I8B * m)
         !$omp parallel do num_threads(nt) if(nt > 1) default(private) &
         !$omp shared(r2, v2, renc2, cache) &
         !$omp firstprivate(m, dt) schedule(static)
         do k = 1, m
            j = cache%cross_idx2(k)
            r2_renc = renc2(j)
            call compute_step_radial_only_one(r2(1, j), r2(2, j), r2(3, j), v2(1, j), v2(2, j), v2(3, j), r2_renc, dt, &
                                              cache%rmin_c(k), cache%rmax_c(k))
         end do
         !$omp end parallel do

         if ((.not. cache%lperm_valid) .or. (.not. allocated(cache%perm_cross)) .or. (size(cache%perm_cross) /= m)) then
            if (allocated(cache%perm_cross)) deallocate(cache%perm_cross)
            allocate(cache%perm_cross(m))
            cache%perm_cross(:) = [(k, k = 1, m)]
            call util_sort(cache%rmin_c, cache%perm_cross)
            cache%lperm_valid = .true.
         else
            call sort_perm_adaptive(cache%rmin_c, cache%perm_cross, m)
         end if

         do k = 1, m
            p = cache%perm_cross(k)
            cache%orig_j_s(k) = cache%cross_idx2(p)
            cache%rmin_s(k)   = cache%rmin_c(p)
            cache%rmax_s(k)   = cache%rmax_c(p)
         end do

         cache%rmax_prefix(1) = cache%rmax_s(1)
         do k = 2, m
            cache%rmax_prefix(k) = max(cache%rmax_prefix(k - 1), cache%rmax_s(k))
         end do

         nt = 1 ! team size for this loop's work (1: serial)
         !$ nt = omp_tuning_nthreads(int(m, I8B) + 8_I8B * n1)
         !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(guided) &
         !$omp shared(r1, v1, r2, v2, renc1, renc2, p_rmin, p_rmax, p_xmin, p_xmax, p_ymin, p_ymax, p_zmin, p_zmax, &
         !$omp        cache, buckets) &
         !$omp firstprivate(n1, m, dt)
         do i = 1, n1
            prmin = p_rmin(i)
            prmax = p_rmax(i)
            if ((cache%rmax_prefix(m) < prmin) .or. (cache%rmin_s(1) > prmax)) cycle

            ! Binary search k_lo: smallest index with rmax_prefix(k) >= prmin
            lo = 1
            hi = m
            do while (lo < hi)
               mid = lo + (hi - lo) / 2
               if (cache%rmax_prefix(mid) < prmin) then
                  lo = mid + 1
               else
                  hi = mid
               end if
            end do
            k_lo = lo
            if (cache%rmin_s(k_lo) > prmax) cycle

            ! Binary search k_hi: largest index with rmin_s(k) <= prmax
            lo = k_lo
            hi = m
            do while (lo < hi)
               mid = lo + (hi - lo + 1) / 2
               if (cache%rmin_s(mid) <= prmax) then
                  lo = mid
               else
                  hi = mid - 1
               end if
            end do
            k_hi = lo

            px    = r1(1, i); py  = r1(2, i); pz  = r1(3, i)
            pvx   = v1(1, i); pvy = v1(2, i); pvz = v1(3, i)
            prenc = renc1(i)
            pxmin = p_xmin(i); pxmax = p_xmax(i)
            pymin = p_ymin(i); pymax = p_ymax(i)
            pzmin = p_zmin(i); pzmax = p_zmax(i)

            do k = k_lo, k_hi
               if (cache%rmax_s(k) < prmin) cycle
               j = cache%orig_j_s(k)
               r2_renc = renc2(j)
               x0 = r2(1, j); x1 = x0 + dt * v2(1, j)
               pad_j = r2_renc + RSWEEP_PAD_REL * (r2_renc + abs(x0) + abs(x1))
               if ((min(x0, x1) - pad_j > pxmax) .or. (max(x0, x1) + pad_j < pxmin)) cycle
               y0 = r2(2, j); y1 = y0 + dt * v2(2, j)
               pad_j = r2_renc + RSWEEP_PAD_REL * (r2_renc + abs(y0) + abs(y1))
               if ((min(y0, y1) - pad_j > pymax) .or. (max(y0, y1) + pad_j < pymin)) cycle
               z0 = r2(3, j); z1 = z0 + dt * v2(3, j)
               pad_j = r2_renc + RSWEEP_PAD_REL * (r2_renc + abs(z0) + abs(z1))
               if ((min(z0, z1) - pad_j > pzmax) .or. (max(z0, z1) + pad_j < pzmin)) cycle
               call encounter_check_one(x0 - px, y0 - py, z0 - pz, &
                                        v2(1, j) - pvx, v2(2, j) - pvy, v2(3, j) - pvz, &
                                        prenc + r2_renc, dt, lenc_ij, lvdotr_ij)
               if (lenc_ij) call bucket_push(buckets(i), i, j, lvdotr_ij)
            end do
         end do
         !$omp end parallel do
      end if

      call collapse_buckets(buckets, n1, nenc, index1, index2, lvdotr)
      deallocate(buckets)

      return
   end subroutine encounter_check_all_sort_and_sweep_double


   subroutine encounter_check_all_sweep_pltp(n1, n2, r1, v1, r2, v2, renc1, dt, nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Broad phase for massive body-test particle encounter checks. Each step the massive bodies (few) are sorted by
      !! the squared radial interval [rmin2, rmax2] they cover during the step, padded by their encounter radius; each test
      !! particle then finds the massive bodies whose intervals overlap its own, and only those pairs go through a step
      !! AABB test and the exact closest-approach test (encounter_check_one). Zero sqrt calls on test particles and zero
      !! heap allocations in serial mode for typical hit counts.
      implicit none
      ! Arguments
      integer(I4B),                            intent(in)  :: n1
         !! Number of massive bodies
      integer(I4B),                            intent(in)  :: n2
         !! Number of test particles
      real(DP),     dimension(:,:),            intent(in)  :: r1, v1
         !! Positions and velocities of the massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: r2, v2
         !! Positions and velocities of the test particles
      real(DP),     dimension(:),              intent(in)  :: renc1
         !! Encounter radii of the massive bodies
      real(DP),                                intent(in)  :: dt
         !! Step size
      integer(I8B),                            intent(out) :: nenc
         !! Total number of encounters
      integer(I4B), dimension(:), allocatable, intent(out) :: index1
         !! List of indices for body 1 (massive body) in each encounter
      integer(I4B), dimension(:), allocatable, intent(out) :: index2
         !! List of indices for body 2 (test particle) in each encounter
      logical,      dimension(:), allocatable, intent(out) :: lvdotr
         !! Logical flag indicating the sign of v .dot. x
      ! Internals
      integer(I4B), parameter :: BLOCK_SIZE = 256 !! Test particles per work block (and per encounter bucket)
      integer(I4B), parameter :: LINEAR_SEARCH_MAX = 64 !! Up to this many massive bodies, count instead of binary search
      integer(I4B), parameter :: NSTACK_HITS = 64 !! Stack hit buffer size for serial zero-alloc sweeps
      integer(I4B) :: nt, nblock, ib, j, j0, j1, k, i, lo, hi, mid, k_lo, k_hi, pkey, n_serial
      real(DP)     :: rmin2, rmax2, x0, y0, z0, x1, y1, z1, pad_j, kkey
      logical      :: lenc_ij, lvdotr_ij
      real(DP),         dimension(BLOCK_SIZE)  :: b_rmin2, b_rmax2
      integer(I4B),     dimension(NSTACK_HITS) :: ser_i1, ser_i2
      logical,          dimension(NSTACK_HITS) :: ser_lv
      integer(I4B),     dimension(LINEAR_SEARCH_MAX) :: perm_s
      integer(I4B),     dimension(:), allocatable :: perm_h
      integer(I4B),     dimension(n1) :: perm
      real(DP),         dimension(n1) :: p_rmin, p_rmax, p_xmin, p_xmax, p_ymin, p_ymax, p_zmin, p_zmax
      real(DP),         dimension(n1) :: s_rmin2, s_rmax2, s_rmax2_prefix
      type(enc_bucket), dimension(:), allocatable :: buckets
      type(enc_bucket) :: ser_spill

      nenc = 0_I8B
      if ((n1 <= 0) .or. (n2 <= 0)) return

      ! Step radial interval and AABB of each massive body, then the massive bodies sorted by rmin, with the running
      ! maximum of rmax**2 so that a range check finds the first one that can reach a given radius
      do i = 1, n1
         call compute_step_radial_aabb_one(r1(1, i), r1(2, i), r1(3, i), v1(1, i), v1(2, i), v1(3, i), renc1(i), dt, &
                                           p_rmin(i), p_rmax(i), p_xmin(i), p_xmax(i), p_ymin(i), p_ymax(i), p_zmin(i), p_zmax(i))
      end do
      if (n1 <= LINEAR_SEARCH_MAX) then
         do k = 1, n1
            perm_s(k) = k
         end do
         do k = 2, n1
            pkey = perm_s(k)
            kkey = p_rmin(pkey)
            j = k - 1
            do while (j >= 1)
               if (p_rmin(perm_s(j)) <= kkey) exit
               perm_s(j + 1) = perm_s(j)
               j = j - 1
            end do
            perm_s(j + 1) = pkey
         end do
         perm(1:n1) = perm_s(1:n1)
      else
         call util_sort(p_rmin, perm_h)
         perm(1:n1) = perm_h(1:n1)
      end if

      do k = 1, n1
         s_rmin2(k) = max(0.0_DP, p_rmin(perm(k)))**2
         s_rmax2(k) = max(0.0_DP, p_rmax(perm(k)))**2
      end do
      s_rmax2_prefix(1) = s_rmax2(1)
      do k = 2, n1
         s_rmax2_prefix(k) = max(s_rmax2_prefix(k - 1), s_rmax2(k))
      end do

      nblock = (n2 + BLOCK_SIZE - 1) / BLOCK_SIZE
      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(4_I8B * n2)

      if (nt <= 1) then
         n_serial = 0
         do ib = 1, nblock
            j0 = (ib - 1) * BLOCK_SIZE + 1
            j1 = min(n2, ib * BLOCK_SIZE)
            do j = j0, j1
               call compute_step_radial2_only_one(r2(1, j), r2(2, j), r2(3, j), v2(1, j), v2(2, j), v2(3, j), dt, &
                                                  b_rmin2(j - j0 + 1), b_rmax2(j - j0 + 1))
            end do
            do j = j0, j1
               rmin2 = b_rmin2(j - j0 + 1)
               rmax2 = b_rmax2(j - j0 + 1)
               if ((s_rmax2_prefix(n1) < rmin2) .or. (s_rmin2(1) > rmax2)) cycle
               if (n1 <= LINEAR_SEARCH_MAX) then
                  k_lo = 1
                  k_hi = 0
                  do k = 1, n1
                     k_lo = k_lo + merge(1, 0, s_rmax2_prefix(k) < rmin2)
                     k_hi = k_hi + merge(1, 0, s_rmin2(k) <= rmax2)
                  end do
                  if (k_lo > k_hi) cycle
               else
                  lo = 1; hi = n1
                  do while (lo < hi)
                     mid = lo + (hi - lo) / 2
                     if (s_rmax2_prefix(mid) < rmin2) then
                        lo = mid + 1
                     else
                        hi = mid
                     end if
                  end do
                  k_lo = lo
                  if (s_rmin2(k_lo) > rmax2) cycle
                  lo = k_lo; hi = n1
                  do while (lo < hi)
                     mid = lo + (hi - lo + 1) / 2
                     if (s_rmin2(mid) <= rmax2) then
                        lo = mid
                     else
                        hi = mid - 1
                     end if
                  end do
                  k_hi = lo
               end if

               x0 = r2(1, j); x1 = x0 + dt * v2(1, j)
               y0 = r2(2, j); y1 = y0 + dt * v2(2, j)
               z0 = r2(3, j); z1 = z0 + dt * v2(3, j)
               do k = k_lo, k_hi
                  if (s_rmax2(k) < rmin2) cycle
                  i = perm(k)
                  pad_j = RSWEEP_PAD_REL * (abs(x0) + abs(x1))
                  if ((min(x0, x1) - pad_j > p_xmax(i)) .or. (max(x0, x1) + pad_j < p_xmin(i))) cycle
                  pad_j = RSWEEP_PAD_REL * (abs(y0) + abs(y1))
                  if ((min(y0, y1) - pad_j > p_ymax(i)) .or. (max(y0, y1) + pad_j < p_ymin(i))) cycle
                  pad_j = RSWEEP_PAD_REL * (abs(z0) + abs(z1))
                  if ((min(z0, z1) - pad_j > p_zmax(i)) .or. (max(z0, z1) + pad_j < p_zmin(i))) cycle
                  call encounter_check_one(x0 - r1(1, i), y0 - r1(2, i), z0 - r1(3, i), &
                                           v2(1, j) - v1(1, i), v2(2, j) - v1(2, i), v2(3, j) - v1(3, i), &
                                           renc1(i), dt, lenc_ij, lvdotr_ij)
                  if (lenc_ij) then
                     if (n_serial < NSTACK_HITS) then
                        n_serial = n_serial + 1
                        ser_i1(n_serial) = i
                        ser_i2(n_serial) = j
                        ser_lv(n_serial) = lvdotr_ij
                     else
                        call bucket_push(ser_spill, i, j, lvdotr_ij)
                     end if
                  end if
               end do
            end do
         end do
         nenc = int(n_serial, kind=I8B) + int(ser_spill%n, kind=I8B)
         if (nenc > 0_I8B) then
            allocate(index1(nenc), index2(nenc), lvdotr(nenc))
            if (n_serial > 0) then
               index1(1:n_serial) = ser_i1(1:n_serial)
               index2(1:n_serial) = ser_i2(1:n_serial)
               lvdotr(1:n_serial) = ser_lv(1:n_serial)
            end if
            if (ser_spill%n > 0) then
               index1(n_serial+1:) = ser_spill%idx1(1:ser_spill%n)
               index2(n_serial+1:) = ser_spill%idx2(1:ser_spill%n)
               lvdotr(n_serial+1:) = ser_spill%lvdotr(1:ser_spill%n)
            end if
            if (nenc > 1_I8B) call sort_pairs_canonical(nenc, index1, index2, lvdotr)
         end if
         return
      end if

      allocate(buckets(nblock))

      !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(static) &
      !$omp shared(r1, v1, r2, v2, renc1, perm, s_rmin2, s_rmax2, s_rmax2_prefix, p_xmin, p_xmax, p_ymin, p_ymax, &
      !$omp        p_zmin, p_zmax, buckets) &
      !$omp firstprivate(n1, n2, nblock, dt)
      do ib = 1, nblock
         j0 = (ib - 1) * BLOCK_SIZE + 1
         j1 = min(n2, ib * BLOCK_SIZE)
         ! Radial intervals of the block's test particles first, in a loop of its own so that it vectorizes
         do j = j0, j1
            call compute_step_radial2_only_one(r2(1, j), r2(2, j), r2(3, j), v2(1, j), v2(2, j), v2(3, j), dt, &
                                               b_rmin2(j - j0 + 1), b_rmax2(j - j0 + 1))
         end do
         do j = j0, j1
            rmin2 = b_rmin2(j - j0 + 1)
            rmax2 = b_rmax2(j - j0 + 1)
            if ((s_rmax2_prefix(n1) < rmin2) .or. (s_rmin2(1) > rmax2)) cycle

            ! Massive bodies k_lo..k_hi (in rmin order) can overlap: k_lo is the first whose running maximum rmax2 reaches
            ! rmin2, k_hi the last whose rmin2 does not exceed rmax2
            if (n1 <= LINEAR_SEARCH_MAX) then
               ! Few massive bodies: branch-free counts over the sorted arrays beat binary searches
               k_lo = 1
               k_hi = 0
               do k = 1, n1
                  k_lo = k_lo + merge(1, 0, s_rmax2_prefix(k) < rmin2)
                  k_hi = k_hi + merge(1, 0, s_rmin2(k) <= rmax2)
               end do
               if (k_lo > k_hi) cycle
            else
               lo = 1
               hi = n1
               do while (lo < hi)
                  mid = lo + (hi - lo) / 2
                  if (s_rmax2_prefix(mid) < rmin2) then
                     lo = mid + 1
                  else
                     hi = mid
                  end if
               end do
               k_lo = lo
               if (s_rmin2(k_lo) > rmax2) cycle

               lo = k_lo
               hi = n1
               do while (lo < hi)
                  mid = lo + (hi - lo + 1) / 2
                  if (s_rmin2(mid) <= rmax2) then
                     lo = mid
                  else
                     hi = mid - 1
                  end if
               end do
               k_hi = lo
            end if

            x0 = r2(1, j); x1 = x0 + dt * v2(1, j)
            y0 = r2(2, j); y1 = y0 + dt * v2(2, j)
            z0 = r2(3, j); z1 = z0 + dt * v2(3, j)
            do k = k_lo, k_hi
               if (s_rmax2(k) < rmin2) cycle
               i = perm(k)
               pad_j = RSWEEP_PAD_REL * (abs(x0) + abs(x1))
               if ((min(x0, x1) - pad_j > p_xmax(i)) .or. (max(x0, x1) + pad_j < p_xmin(i))) cycle
               pad_j = RSWEEP_PAD_REL * (abs(y0) + abs(y1))
               if ((min(y0, y1) - pad_j > p_ymax(i)) .or. (max(y0, y1) + pad_j < p_ymin(i))) cycle
               pad_j = RSWEEP_PAD_REL * (abs(z0) + abs(z1))
               if ((min(z0, z1) - pad_j > p_zmax(i)) .or. (max(z0, z1) + pad_j < p_zmin(i))) cycle
               call encounter_check_one(x0 - r1(1, i), y0 - r1(2, i), z0 - r1(3, i), &
                                        v2(1, j) - v1(1, i), v2(2, j) - v1(2, i), v2(3, j) - v1(3, i), &
                                        renc1(i), dt, lenc_ij, lvdotr_ij)
               if (lenc_ij) call bucket_push(buckets(ib), i, j, lvdotr_ij)
            end do
         end do
      end do
      !$omp end parallel do

      ! The pairs come out in canonical order, whatever the blocks or threads
      call collapse_buckets(buckets, nblock, nenc, index1, index2, lvdotr)
      deallocate(buckets)

      return
   end subroutine encounter_check_all_sweep_pltp


   subroutine encounter_check_all_triangular_one(i, n, xi, yi, zi, vxi, vyi, vzi, x, y, z, vx, vy, vz, renci, renc, &
                                                 dt, ind_arr, lenci)
      !! author: David A. Minton
      !!
      !! Check for encounters between the ith body and all other bodies.
      !! This is the upper triangular (double loop) version.
      implicit none
      ! Arguments
      integer(I4B),                       intent(in)  :: i
         !! Index of the ith body that is being checked
      integer(I4B),                       intent(in)  :: n
         !! Total number of bodies being checked
      real(DP),                           intent(in)  :: xi, yi, zi
         !! Position vector components of the ith body
      real(DP),                           intent(in)  :: vxi, vyi, vzi
         !! Velocity vector components of the ith body
      real(DP),             dimension(:), intent(in)  :: x, y, z
         !! Arrays of position vector components of all bodies
      real(DP),             dimension(:), intent(in)  :: vx, vy, vz
         !! Arrays of velocity vector components of all bodies
      real(DP),                           intent(in)  :: renci
         !! Encounter radius of the ith body
      real(DP),             dimension(:), intent(in)  :: renc
         !! Array of encounter radii of all bodies
      real(DP),                           intent(in)  :: dt
         !! Step size
      integer(I4B),         dimension(:), intent(in)  :: ind_arr
         !! Index array [1, 2, ..., n]
      class(encounter_list),              intent(out) :: lenci
         !! Output encounter lists containing number of encounters, the v.dot.r direction array, and the index list of encountering
         !! bodies
      ! Internals
      integer(I4B) :: j
      integer(I8B) :: nenci
      real(DP) :: xr, yr, zr, vxr, vyr, vzr, renc12
      logical, dimension(n) :: lencounteri, lvdotri

#ifdef DOCONLOC
      do concurrent(j = i+1:n) shared(lencounteri, lvdotri, renci, renc) local(xr, yr, zr, vxr, vyr, vzr, renc12)
#else
      do concurrent(j = i+1:n)
#endif
         xr = x(j) - xi
         yr = y(j) - yi
         zr = z(j) - zi
         vxr = vx(j) - vxi
         vyr = vy(j) - vyi
         vzr = vz(j) - vzi
         renc12 = renci + renc(j)
         call encounter_check_one(xr, yr, zr, vxr, vyr, vzr, renc12, dt, lencounteri(j), lvdotri(j))
      end do
      nenci = count(lencounteri(i+1:n))
      if (nenci > 0_I8B) then
         allocate(lenci%lvdotr(nenci), lenci%index1(nenci), lenci%index2(nenci))
         lenci%nenc = nenci
         lenci%index1(:) = i
         lenci%index2(:) = pack(ind_arr(i+1:n), lencounteri(i+1:n))
         lenci%lvdotr(:) = pack(lvdotri(i+1:n), lencounteri(i+1:n))
      end if

      return
   end subroutine encounter_check_all_triangular_one


   subroutine encounter_check_all_triangular_plpl(npl, r, v, renc, dt, nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Check for encounters between massive bodies. Split off from the main subroutine for performance
      !! This is the upper triangular (double loop) version.
      implicit none
      ! Arguments
      integer(I4B),                            intent(in)  :: npl
         !! Total number of massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: r
         !! Position vectors of massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: v
         !! Velocity vectors of massive bodies
      real(DP),     dimension(:),              intent(in)  :: renc
         !! Critical radii of massive bodies that defines an encounter
      real(DP),                                intent(in)  :: dt
         !! Step size
      integer(I8B),                            intent(out) :: nenc
         !! Total number of encounters
      integer(I4B), dimension(:), allocatable, intent(out) :: index1
         !! List of indices for body 1 in each encounter
      integer(I4B), dimension(:), allocatable, intent(out) :: index2
         !! List of indices for body 2 in each encounter
      logical,      dimension(:), allocatable, intent(out) :: lvdotr
         !! Logical flag indicating the sign of v .dot. x
      ! Internals
      integer(I4B) :: nt
      integer(I4B) :: i
      integer(I4B), dimension(:), allocatable, save :: ind_arr
      type(collision_list_plpl), dimension(npl) :: lenc

      call swiftest_util_index_array(ind_arr, npl)

      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(int(npl, I8B) * (npl - 1))
      !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(static)&
      !$omp shared(r, v, renc, lenc, ind_arr) &
      !$omp firstprivate(npl, dt)
      do i = 1, npl
         call encounter_check_all_triangular_one(i, npl, r(1, i), r(2, i), r(3, i), &
                                                         v(1, i), v(2, i), v(3, i), &
                                                         r(1, :), r(2, :), r(3, :), &
                                                         v(1, :), v(2, :), v(3, :), &
                                                         renc(i), renc(:), dt, ind_arr(:), lenc(i))
         if (lenc(i)%nenc > 0_I8B) lenc(i)%index1(:) = i
      end do
      !$omp end parallel do

      call encounter_check_collapse_ragged_list(lenc, npl, nenc, index1, index2, lvdotr)

      return
   end subroutine encounter_check_all_triangular_plpl


   subroutine encounter_check_all_triangular_plplm(nplm, nplt, rplm, vplm, rplt, vplt, rencm, renct, dt, &
                                                   nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Check for encounters between massive bodies and partially interacting bodies. Split off from the main subroutine
      !! for performance. This is the upper triangular (double loop) version.
      implicit none
      ! Arguments
      integer(I4B),                            intent(in)  :: nplm
         !! Total number of fully interacting massive bodies
      integer(I4B),                            intent(in)  :: nplt
         !! Total number of partially interacting massive bodies (GM < GMTINY)
      real(DP),     dimension(:,:),            intent(in)  :: rplm
         !! Position vectors of fully interacting massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: vplm
         !! Velocity vectors of fully interacting massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: rplt
         !! Position vectors of partially interacting massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: vplt
         !! Velocity vectors of partially interacting massive bodies
      real(DP),     dimension(:),              intent(in)  :: rencm
         !! Critical radii of fully interacting massive bodies that defines an encounter
      real(DP),     dimension(:),              intent(in)  :: renct
         !! Critical radii of partially interacting massive bodies that defines an encounter
      real(DP),                                intent(in)  :: dt
         !! Step size
      integer(I8B),                            intent(out) :: nenc
         !! Total number of encounters
      integer(I4B), dimension(:), allocatable, intent(out) :: index1
         !! List of indices for body 1 in each encounter
      integer(I4B), dimension(:), allocatable, intent(out) :: index2
         !! List of indices for body 2 in each encounter
      logical,      dimension(:), allocatable, intent(out) :: lvdotr
         !! Logical flag indicating the sign of v .dot. x
      ! Internals
      integer(I4B) :: nt
      integer(I4B) :: i
      integer(I4B), dimension(:), allocatable, save :: ind_arr
      type(collision_list_plpl), dimension(nplm) :: lenc

      call swiftest_util_index_array(ind_arr, nplt)

      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(2_I8B * nplm * nplt)
      !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(dynamic)&
      !$omp shared(rplm, vplm, rplt, vplt, rencm, renct, lenc, ind_arr) &
      !$omp firstprivate(nplm, nplt, dt)
      do i = 1, nplm
         call encounter_check_all_triangular_one(0, nplt, rplm(1, i), rplm(2, i), rplm(3, i), &
                                                          vplm(1, i), vplm(2, i), vplm(3, i), &
                                                          rplt(1, :), rplt(2, :), rplt(3, :), &
                                                          vplt(1, :), vplt(2, :), vplt(3, :), &
                                                          rencm(i), renct(:), dt, ind_arr(:), lenc(i))
         if (lenc(i)%nenc > 0_I8B) lenc(i)%index1(:) = i
      end do
      !$omp end parallel do

      call encounter_check_collapse_ragged_list(lenc, nplm, nenc, index1, index2, lvdotr)

      return
   end subroutine encounter_check_all_triangular_plplm


   subroutine encounter_check_all_triangular_pltp(npl, ntp, rpl, vpl, rtp, vtp, renc, dt, &
                                                  nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Check for encounters between massive bodies and test particles. Split off from the main subroutine for performance
      !! This is the upper triangular (double loop) version.
      implicit none
      ! Arguments
      integer(I4B),                            intent(in)  :: npl
         !! Total number of massive bodies
      integer(I4B),                            intent(in)  :: ntp
         !! Total number of test particles
      real(DP),     dimension(:,:),            intent(in)  :: rpl
         !! Position vectors of massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: vpl
         !! Velocity vectors of massive bodies
      real(DP),     dimension(:,:),            intent(in)  :: rtp
         !! Position vectors of test particles
      real(DP),     dimension(:,:),            intent(in)  :: vtp
         !! Velocity vectors of test particles
      real(DP),     dimension(:),              intent(in)  :: renc
         !! Critical radii of massive bodies that defines an encounter
      real(DP),                                intent(in)  :: dt
         !! Step size
      integer(I8B),                            intent(out) :: nenc
         !! Total number of encounters
      integer(I4B), dimension(:), allocatable, intent(out) :: index1
         !! List of indices for body 1 in each encounter
      integer(I4B), dimension(:), allocatable, intent(out) :: index2
         !! List of indices for body 2 in each encounter
      logical,      dimension(:), allocatable, intent(out) :: lvdotr
         !! Logical flag indicating the sign of v .dot. x
      ! Internals
      integer(I4B) :: nt
      integer(I4B) :: i
      integer(I4B), dimension(:), allocatable, save :: ind_arr
      type(collision_list_pltp), dimension(npl) :: lenc
      real(DP), dimension(ntp) :: renct

      call swiftest_util_index_array(ind_arr, ntp)
      renct(:) = 0.0_DP

      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(2_I8B * npl * ntp)
      !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(dynamic)&
      !$omp shared(rpl, vpl, rtp, vtp, renc, renct, lenc, ind_arr) &
      !$omp firstprivate(npl, ntp, dt)
      do i = 1, npl
         call encounter_check_all_triangular_one(0, ntp, rpl(1, i), rpl(2, i), rpl(3, i), &
                                                         vpl(1, i), vpl(2, i), vpl(3, i), &
                                                         rtp(1, :), rtp(2, :), rtp(3, :), &
                                                         vtp(1, :), vtp(2, :), vtp(3, :), &
                                                         renc(i), renct(:), dt, ind_arr(:), lenc(i))
         if (lenc(i)%nenc > 0_I8B) lenc(i)%index1(:) = i
      end do
      !$omp end parallel do

      call encounter_check_collapse_ragged_list(lenc, npl, nenc, index1, index2, lvdotr)

      return
   end subroutine encounter_check_all_triangular_pltp


   elemental module subroutine encounter_check_one(xr, yr, zr, vxr, vyr, vzr, renc, dt, lencounter, lvdotr)
      !! author: David A. Minton
      !!
      !! Determine whether a test particle and planet are having or will have an encounter within the next time step
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: rmvs_chk_ind.f90
      !! Adapted from Hal Levison's Swift routine rmvs_chk_ind.f
      implicit none
      ! Arguments
      real(DP), value, intent(in)  :: xr, yr, zr
         !! Relative distance vector components
      real(DP), value, intent(in)  :: vxr, vyr, vzr
         !! Relative velocity vector components
      real(DP), value, intent(in)  :: renc
         !! Critical encounter distance
      real(DP), value, intent(in)  :: dt
         !! Step size (negative in a backward run)
      logical,         intent(out) :: lencounter
         !! Flag indicating that an encounter has occurred
      logical,         intent(out) :: lvdotr
         !! Logical flag indicating the direction of the v .dot. r vector along the direction of time (true: approaching)
      ! Internals
      real(DP) :: r2crit, r2min, r2, v2, vdotr, tmin, adt

      r2 = xr**2 + yr**2 + zr**2
      r2crit = renc**2
      ! Along the direction of time: v.r and dt are taken with the sign of dt, so a backward step is a forward one
      adt = abs(dt)

      if (r2 > r2crit) then
         vdotr = sign(1.0_DP, dt) * (vxr * xr + vyr * yr + vzr * zr)
         if (vdotr > 0.0_DP) then
            r2min = r2
         else
            v2 = vxr**2 + vyr**2 + vzr**2
            if (v2 <= VSMALL) then
               r2min = r2
            else
               tmin = -vdotr / v2

               if (tmin < adt) then
                  r2min = r2 - vdotr**2 / v2
               else
                  r2min = r2 + 2 * vdotr * adt + v2 * adt**2
               end if
            end if
         end if
      else
         vdotr = -1.0_DP
         r2min = r2
      end if

      lvdotr = (vdotr < 0.0_DP)
      lencounter = lvdotr .and. (r2min <= r2crit)

      return
   end subroutine encounter_check_one


   module subroutine encounter_check_collapse_ragged_list(ragged_list, n1, nenc, index1, index2, lvdotr)
      !! author: David A. Minton
      !!
      !! Collapses a ragged index list (one encounter list per body) into a pair of index arrays and a vdotr logical array (optional)
      implicit none
      ! Arguments
      class(encounter_list), dimension(:),              intent(in)            :: ragged_list
         !! The ragged encounter list
      integer(I4B),                                     intent(in)            :: n1
         !! Number of bodies 1
      integer(I8B),                                     intent(out)           :: nenc
         !! Total number of encounters
      integer(I4B),          dimension(:), allocatable, intent(out)           :: index1
         !! Array of indices for body 1
      integer(I4B),          dimension(:), allocatable, intent(out)           :: index2
         !! Array of indices for body 2
      logical,               dimension(:), allocatable, intent(out), optional :: lvdotr
         !! Array indicating which bodies are approaching
      ! Internals
      integer(I4B) :: nt
      integer(I4B) :: i
      integer(I8B) :: j1, j0, nenci
      integer(I8B), dimension(n1) :: ibeg

      associate(nenc_arr => ragged_list(:)%nenc)
         nenc = sum(nenc_arr(:))
      end associate
      if (nenc == 0_I8B) return

      allocate(index1(nenc))
      allocate(index2(nenc))
      if (present(lvdotr)) allocate(lvdotr(nenc))

      j0 = 1_I8B
      do i = 1, n1
         nenci = ragged_list(i)%nenc
         if (nenci == 0_I8B) cycle
         ibeg(i) = j0
         j0 = j0 + nenci
      end do

      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(nenc / 4_I8B)
      !$omp parallel do simd num_threads(nt) if(nt > 1) default(private) schedule(simd: static)&
      !$omp shared(ragged_list, index1, index2, ibeg, lvdotr) &
      !$omp firstprivate(n1, nt)
      do i = 1, n1
         if (ragged_list(i)%nenc == 0_I8B) cycle
         nenci = ragged_list(i)%nenc
         j0 = ibeg(i)
         j1 = j0 + nenci - 1_I8B
         index1(j0:j1) = ragged_list(i)%index1(:)
         index2(j0:j1) = ragged_list(i)%index2(:)
         if (present(lvdotr)) lvdotr(j0:j1) = ragged_list(i)%lvdotr(:)
      end do
      !$omp end parallel do simd

      return
   end subroutine encounter_check_collapse_ragged_list

end submodule s_encounter_check
