! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(symba) s_symba_util
   use swiftest
   use fraggle
contains

   module subroutine symba_parts(nbody_system, sys, cb, pl, tp, plpl_encounter, pltp_encounter)
      !! author: David A. Minton
      !!
      !! Pointers to a SyMBA system and its parts, as their SyMBA types. A system is passed around as its base class,
      !! and its parts are declared as the base classes of the bodies, so a procedure that needs the SyMBA components
      !! would otherwise open a select type for each. Ask for only the parts needed. A system or part of another type is
      !! an error. The pointers stay associated as long as the system does, so the actual argument must have the target
      !! attribute (as every dummy argument that holds a system does).
      implicit none
      ! Arguments
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! The system, of any type
      class(symba_nbody_system), pointer, optional, intent(out) :: sys
         !! The system, as its own type
      class(symba_cb),           pointer, optional, intent(out) :: cb
         !! The central body
      class(symba_pl),           pointer, optional, intent(out) :: pl
         !! The massive bodies
      class(symba_tp),           pointer, optional, intent(out) :: tp
         !! The test particles
      class(symba_list_plpl),    pointer, optional, intent(out) :: plpl_encounter
         !! The pl-pl encounter list
      class(symba_list_pltp),    pointer, optional, intent(out) :: pltp_encounter
         !! The pl-tp encounter list

      select type(s => nbody_system)
      class is (symba_nbody_system)
         if (present(sys)) sys => s
         if (present(cb)) then
            select type(x => s%cb)
            class is (symba_cb)
               cb => x
            class default
               call symba_parts_error("central body")
            end select
         end if
         if (present(pl)) then
            select type(x => s%pl)
            class is (symba_pl)
               pl => x
            class default
               call symba_parts_error("massive bodies")
            end select
         end if
         if (present(tp)) then
            select type(x => s%tp)
            class is (symba_tp)
               tp => x
            class default
               call symba_parts_error("test particles")
            end select
         end if
         if (present(plpl_encounter)) then
            select type(x => s%plpl_encounter)
            class is (symba_list_plpl)
               plpl_encounter => x
            class default
               call symba_parts_error("pl-pl encounter list")
            end select
         end if
         if (present(pltp_encounter)) then
            select type(x => s%pltp_encounter)
            class is (symba_list_pltp)
               pltp_encounter => x
            class default
               call symba_parts_error("pl-tp encounter list")
            end select
         end if
      class default
         call symba_parts_error("system")
      end select

      return

   contains

      subroutine symba_parts_error(what)
         !! Stop the run: a part of the system is not of the expected type
         character(len=*), intent(in) :: what
            !! The part
         write(*,*) "symba_parts: the " // what // " is not of the SyMBA type"
         call base_util_exit(FAILURE)
      end subroutine symba_parts_error

   end subroutine symba_parts



   module subroutine symba_util_append_pl(self, source, lsource_mask)
      !! author: David A. Minton
      !!
      !! Append components from one massive body object to another.
      !! This method will automatically resize the destination body if it is too small
      implicit none
      !! Arguments
      class(symba_pl), intent(inout) :: self
         !! SyMBA massive body object
      class(swiftest_body), intent(in) :: source
         !! Source object to append
      logical, dimension(:), intent(in) :: lsource_mask
         !! Logical mask indicating which elements to append to

      select type(source)
      class is (symba_pl)
         call util_append(self%levelg, source%levelg, lsource_mask=lsource_mask)
         call util_append(self%levelm, source%levelm, lsource_mask=lsource_mask)
         call util_append(self%rhill_shell, source%rhill_shell, lsource_mask=lsource_mask)
         ! Note: helio_pl does not have its own append method, so we skip back to the base class
         call swiftest_util_append_pl(self, source, lsource_mask)
      class default
         write(*,*) "Invalid object passed to the append method. Source must be of class symba_pl or its descendents!"
         call base_util_exit(FAILURE)
      end select

      return
   end subroutine symba_util_append_pl


   module subroutine symba_util_append_tp(self, source, lsource_mask)
      !! author: David A. Minton
      !!
      !! Append components from test particle object to another.
      !! This method will automatically resize the destination body if it is too small
      implicit none
      !! Arguments
      class(symba_tp),  intent(inout) :: self
         !! SyMBA test particle object
      class(swiftest_body), intent(in) :: source
         !! Source object to append
      logical, dimension(:), intent(in) :: lsource_mask
         !! Logical mask indicating which elements to append to

      select type(source)
      class is (symba_tp)
         call util_append(self%levelg, source%levelg, lsource_mask=lsource_mask)
         call util_append(self%levelm, source%levelm, lsource_mask=lsource_mask)
         ! Note: helio_tp does not have its own append method, so we skip back to the base class
         call swiftest_util_append_tp(self, source, lsource_mask)
      class default
         write(*,*) "Invalid object passed to the append method. Source must be of class symba_tp or its descendents!"
         call base_util_exit(FAILURE)
      end select

      return
   end subroutine symba_util_append_tp


   module subroutine symba_util_dealloc_pl(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatabale arrays
      implicit none
      ! Arguments
      class(symba_pl),  intent(inout) :: self
         !! SyMBA massive body object

      if (allocated(self%levelg)) deallocate(self%levelg)
      if (allocated(self%levelm)) deallocate(self%levelm)
      if (allocated(self%rhill_shell)) deallocate(self%rhill_shell)
      if (allocated(self%rshell_ff)) deallocate(self%rshell_ff)
      if (allocated(self%rshell_ff_gm)) deallocate(self%rshell_ff_gm)
      if (allocated(self%hill_fac)) deallocate(self%hill_fac)
      if (allocated(self%hill_fac_gm)) deallocate(self%hill_fac_gm)
      if (allocated(self%ltaken)) deallocate(self%ltaken)
      self%rshell_ff_dt = -huge(1.0_DP)
      self%hill_fac_gmcb = -huge(1.0_DP)

      call self%helio_pl%dealloc()

      return
   end subroutine symba_util_dealloc_pl


   module subroutine symba_util_dealloc_system(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatables and resets all values to defaults. Acts as a base for a finalizer
      implicit none
      ! Arguments
      class(symba_nbody_system), target, intent(inout) :: self
         !! SyMBA nbody_system object

      self%irec = -1
      if (allocated(self%collider)) deallocate(self%collider)

      call self%helio_nbody_system%dealloc()

      return
   end subroutine symba_util_dealloc_system


   module subroutine symba_util_dealloc_tp(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatabale arrays
      implicit none
      ! Arguments
      class(symba_tp),  intent(inout) :: self
         !! SyMBA test particle object

      if (allocated(self%levelg)) deallocate(self%levelg)
      if (allocated(self%levelm)) deallocate(self%levelm)
      if (allocated(self%ltaken)) deallocate(self%ltaken)

      call self%helio_tp%dealloc()

      return
   end subroutine symba_util_dealloc_tp


   module subroutine symba_util_fill_pl(self, inserts, lfill_list)
      !! author: David A. Minton
      !!
      !! Insert new SyMBA test particle structure into an old one.
      !! This is the inverse of a fill operation.
      !!
      implicit none
      ! Arguments
      class(symba_pl), intent(inout) :: self
         !! SyMBA masive body object
      class(swiftest_body), intent(in) :: inserts
         !! Inserted object
      logical, dimension(:), intent(in) :: lfill_list
         !! Logical array of bodies to merge into the keeps

      associate(keeps => self)
         select type(inserts)
         class is (symba_pl)
            call util_fill(keeps%levelg, inserts%levelg, lfill_list)
            call util_fill(keeps%levelm, inserts%levelm, lfill_list)
            call util_fill(keeps%rhill_shell, inserts%rhill_shell, lfill_list)
            ! Note: helio_pl does not have its own fill method, so we skip back to the base class
            call swiftest_util_fill_pl(keeps, inserts, lfill_list)
         class default
            write(*,*) "Invalid object passed to the fill method. Source must be of class symba_pl or its descendents!"
            call base_util_exit(FAILURE)
         end select
      end associate

      return
   end subroutine symba_util_fill_pl


   module subroutine symba_util_fill_tp(self, inserts, lfill_list)
      !! author: David A. Minton
      !!
      !! Insert new SyMBA test particle structure into an old one.
      !! This is the inverse of a fill operation.
      !!
      implicit none
      ! Arguments
      class(symba_tp), intent(inout) :: self
         !! SyMBA test particle object
      class(swiftest_body), intent(in) :: inserts
         !! Inserted object
      logical, dimension(:), intent(in) :: lfill_list
         !! Logical array of bodies to merge into the keeps

      associate(keeps => self)
         select type(inserts)
         class is (symba_tp)
            call util_fill(keeps%levelg, inserts%levelg, lfill_list)
            call util_fill(keeps%levelm, inserts%levelm, lfill_list)
            ! Note: helio_tp does not have its own fill method, so we skip back to the base class
            call swiftest_util_fill_tp(keeps, inserts, lfill_list)
         class default
            write(*,*) "Invalid object passed to the fill method. Source must be of class symba_tp or its descendents!"
            call base_util_exit(FAILURE)
         end select
      end associate

      return
   end subroutine symba_util_fill_tp


   module subroutine symba_util_flatten_eucl_plpl(self, param)
      !! author: Jacob R. Elliott and David A. Minton
      !!
      !! Turns i,j indices into k index for use in the Euclidean distance matrix. This also sets the lmtiny flag and computes the
      !! number of interactions that excludes semi-interacting bodies with each other (Gmass < GMTINY).
      !! This method will also sort the bodies in descending order by Mass
      !!
      !! Reference:
      !!
      !!    Mélodie Angeletti, Jean-Marie Bonny, Jonas Koko. Parallel Euclidean distance matrix computation on big datasets *.
      !!       2019. hal-0204751
      implicit none
      ! Arguments
      class(symba_pl), intent(inout) :: self
         !! SyMBA massive body object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I8B) :: npl, nplm

      if (self%nbody == 0) then
         self%nplm = 0
         return
      end if

      associate(pl => self, nplplm => self%nplplm)
         npl = int(self%nbody, kind=I8B)
         if (param%lmtiny_pl) then
            pl%lmtiny(1:npl) = pl%Gmass(1:npl) < param%GMTINY
            nplm = count(.not. pl%lmtiny(1:npl))
            pl%GMtiny = param%GMTINY
         else
            nplm = npl
            pl%GMtiny = 0.0_DP
         end if
         pl%nplm = int(nplm, kind=I4B)
         ! number of entries in a strict lower triangle, npl x npl, minus first column including only mutually interacting bodies
         nplplm = nplm * npl - nplm * (nplm + 1_I8B) / 2_I8B

         call swiftest_util_flatten_eucl_plpl(pl, param)
      end associate

      return
   end subroutine symba_util_flatten_eucl_plpl


   module subroutine symba_util_resize_pl(self, nnew)
      !! author: David A. Minton
      !!
      !! Checks the current size of a SyMBA massive body object against the requested size and resizes it if it is too small.
      implicit none
      ! Arguments
      class(symba_pl), intent(inout) :: self
         !! SyMBA massive body object
      integer(I4B), intent(in) :: nnew
         !! New size neded

      call util_resize(self%levelg, nnew)
      call util_resize(self%levelm, nnew)
      call util_resize(self%rhill_shell, nnew)

      call swiftest_util_resize_pl(self, nnew)

      return
   end subroutine symba_util_resize_pl

   module subroutine symba_util_resize_tp(self, nnew)
      !! author: David A. Minton
      !!
      !! Checks the current size of a test particle object against the requested size and resizes it if it is too small.
      implicit none
      ! Arguments
      class(symba_tp), intent(inout) :: self
         !! SyMBA test particle object
      integer(I4B), intent(in):: nnew
         !! New size neded

      call util_resize(self%levelg, nnew)
      call util_resize(self%levelm, nnew)

      call swiftest_util_resize_tp(self, nnew)

      return
   end subroutine symba_util_resize_tp

   pure module subroutine symba_util_pl_at_level(pl, plpl, pltp, extra, nextra, ilev, plist, m)
      !! author: David A. Minton
      !!
      !! The massive bodies at recursion level ilev >= 0, each once, in the order they first appear in the encounter lists. Only
      !! the encounter checks raise the level of a massive body above -1, and only for the bodies of an entry they add to the
      !! pl-pl encounter list or for the massive body of an entry they add to the pl-tp encounter list. So inside the recursion
      !! the bodies at a level are found from those lists, instead of by a scan of every massive body. The recursion takes up to
      !! NTENC**ilev substeps per step, and in a system with many bodies the scans cost far more than the few bodies in
      !! encounters.
      !!
      !! A collision resolved inside the recursion can leave bodies at a level that are in no list (a merged body takes the level
      !! of the larger impactor, and the encounter list is rebuilt). symba_step_recur_system lists the bodies inside the
      !! recursion after each such collision, and they are passed in extra.
      !!
      !! Repeated bodies are skipped by flagging them in pl%ltaken, which is all false between calls. The mask of the bodies
      !! taken is left false (nothing reads it inside the recursion), and symba_step_interp_system resets it after the recursion.
      implicit none
      ! Arguments
      class(symba_pl),                         intent(inout) :: pl
         !! SyMBA massive body object
      class(encounter_list),                   intent(in)    :: plpl
         !! pl-pl encounter list
      class(encounter_list),                   intent(in)    :: pltp
         !! pl-tp encounter list
      integer(I4B), dimension(:), allocatable, intent(in)    :: extra
         !! Other massive bodies that may be inside the recursion (symba_nbody_system%pl_deep)
      integer(I4B),                            intent(in)    :: nextra
         !! Number of bodies in extra
      integer(I4B),                            intent(in)    :: ilev
         !! Recursion level
      integer(I4B), dimension(:), allocatable, intent(inout) :: plist
         !! Indices of the massive bodies at the level. Only plist(1:m) is meaningful.
      integer(I4B),                            intent(out)   :: m
         !! Number of massive bodies at the level
      ! Internals
      integer(I4B) :: i, npl
      integer(I8B) :: k, nmax

      m = 0
      npl = pl%nbody
      if (npl == 0) return
      nmax = 2_I8B * plpl%nenc + pltp%nenc + nextra
      if (nmax == 0_I8B) return
      if (allocated(plist)) then
         if (size(plist, kind=I8B) < min(nmax, int(npl, kind=I8B))) deallocate(plist)
      end if
      if (.not. allocated(plist)) allocate(plist(min(nmax, int(npl, kind=I8B))))

      if (allocated(extra)) then
         call symba_util_pl_at_level_buf(pl, plpl, pltp, extra, nextra, ilev, plist, m)
      else
         call symba_util_pl_at_level_buf(pl, plpl, pltp, [0], 0, ilev, plist, m)
      end if

      return
   end subroutine symba_util_pl_at_level


   pure module subroutine symba_util_pl_at_level_buf(pl, plpl, pltp, extra, nextra, ilev, plist, m)
      !! author: David A. Minton
      !!
      !! Zero-allocation version of symba_util_pl_at_level writing into caller-provided `plist`.
      implicit none
      ! Arguments
      class(symba_pl),               intent(inout) :: pl
      class(encounter_list),         intent(in)    :: plpl
      class(encounter_list),         intent(in)    :: pltp
      integer(I4B), dimension(:),    intent(in)    :: extra
      integer(I4B),                  intent(in)    :: nextra
      integer(I4B),                  intent(in)    :: ilev
      integer(I4B), dimension(:),    intent(out)   :: plist
      integer(I4B),                  intent(out)   :: m
      ! Internals
      integer(I4B) :: i, npl
      integer(I8B) :: k

      m = 0
      npl = pl%nbody
      if (npl == 0) return
      if ((2_I8B * plpl%nenc + pltp%nenc + nextra) == 0_I8B) return

      ! Each body at the level is taken where it first appears, and flagged in pl%ltaken so that it is not taken again
      if (allocated(pl%ltaken)) then
         if (size(pl%ltaken) < npl) deallocate(pl%ltaken)
      end if
      if (.not. allocated(pl%ltaken)) allocate(pl%ltaken(npl), source=.false.)
      do k = 1_I8B, plpl%nenc
         call take(plpl%index1(k), pl%levelg, pl%ltaken, m, plist)
         call take(plpl%index2(k), pl%levelg, pl%ltaken, m, plist)
      end do
      do i = 1, nextra
         call take(extra(i), pl%levelg, pl%ltaken, m, plist)
      end do
      do k = 1_I8B, pltp%nenc
         call take(pltp%index1(k), pl%levelg, pl%ltaken, m, plist)
      end do
      ! Clear the flags, so that they are all false for the next call, and leave the mask of the bodies taken false
      do i = 1, m
         pl%ltaken(plist(i)) = .false.
         pl%lmask(plist(i)) = .false.
      end do

      return

   contains

      pure subroutine take(j, levelg, ltaken, m, plist)
         !! Take body j if it is at the level and not taken yet
         implicit none
         integer(I4B),               intent(in)    :: j
            !! Index of a massive body in an encounter list entry (0 or less for none)
         integer(I4B), dimension(:), intent(in)    :: levelg
            !! Recursion level of each massive body
         logical,      dimension(:), intent(inout) :: ltaken
            !! Whether each massive body is taken
         integer(I4B),               intent(inout) :: m
            !! Number of bodies taken
         integer(I4B), dimension(:), intent(inout) :: plist
            !! Indices of the bodies taken

         if ((j < 1) .or. (j > npl)) return
         if (levelg(j) /= ilev) return
         if (ltaken(j)) return
         ltaken(j) = .true.
         m = m + 1
         plist(m) = j

         return
      end subroutine take

   end subroutine symba_util_pl_at_level_buf


   pure module subroutine symba_util_tp_at_level(tp, pltp, ilev, lset_mask, jlist, m)
      !! author: David A. Minton
      !!
      !! The test particles at recursion level ilev >= 0, each once. Inside the recursion only the test particles in the
      !! pl-tp encounter list can be at a level, so they are found from the list instead of by a scan of every test particle
      !! (see symba_util_pl_at_level).
      implicit none
      ! Arguments
      class(symba_tp),                         intent(inout) :: tp
         !! SyMBA test particle object
      class(encounter_list),                   intent(in)    :: pltp
         !! pl-tp encounter list
      integer(I4B),                            intent(in)    :: ilev
         !! Recursion level
      logical,                                 intent(in)    :: lset_mask
         !! Set tp%lmask of every listed test particle to whether it is active, as the drift does
      integer(I4B), dimension(:), allocatable, intent(inout) :: jlist
         !! Indices of the test particles at the level. Only jlist(1:m) is meaningful.
      integer(I4B),                            intent(out)   :: m
         !! Number of test particles at the level

      m = 0
      if ((pltp%nenc == 0_I8B) .or. (tp%nbody == 0)) return
      if (allocated(jlist)) then
         if (size(jlist, kind=I8B) < pltp%nenc) deallocate(jlist)
      end if
      if (.not. allocated(jlist)) allocate(jlist(pltp%nenc))

      call symba_util_tp_at_level_buf(tp, pltp, ilev, lset_mask, jlist, m)

      return
   end subroutine symba_util_tp_at_level


   pure module subroutine symba_util_tp_at_level_buf(tp, pltp, ilev, lset_mask, jlist, m)
      !! author: David A. Minton
      !!
      !! Zero-allocation, sort-free version of symba_util_tp_at_level using `tp%ltaken` for O(nenc) deduplication into `jlist`.
      implicit none
      ! Arguments
      class(symba_tp),               intent(inout) :: tp
      class(encounter_list),         intent(in)    :: pltp
      integer(I4B),                  intent(in)    :: ilev
      logical,                       intent(in)    :: lset_mask
      integer(I4B), dimension(:),    intent(out)   :: jlist
      integer(I4B),                  intent(out)   :: m
      ! Internals
      integer(I4B) :: i, j, ntp
      integer(I8B) :: k

      m = 0
      if (pltp%nenc == 0_I8B) return
      ntp = tp%nbody
      if (ntp == 0) return

      if (allocated(tp%ltaken)) then
         if (size(tp%ltaken) < ntp) deallocate(tp%ltaken)
      end if
      if (.not. allocated(tp%ltaken)) allocate(tp%ltaken(ntp), source=.false.)

      do k = 1_I8B, pltp%nenc
         j = pltp%index2(k)
         if ((j < 1) .or. (j > ntp)) cycle
         if (lset_mask) then
            tp%lmask(j) = tp%status(j) /= INACTIVE
            if (.not. (tp%lmask(j) .and. (tp%levelg(j) == ilev))) cycle
         else
            if ((tp%status(j) == INACTIVE) .or. (tp%levelg(j) /= ilev)) cycle
         end if
         if (tp%ltaken(j)) cycle
         tp%ltaken(j) = .true.
         m = m + 1
         jlist(m) = j
      end do
      do i = 1, m
         tp%ltaken(jlist(i)) = .false.
      end do

      return
   end subroutine symba_util_tp_at_level_buf


   elemental module function symba_util_shell_radius(Gmass, dt) result(r)
      !! author: David A. Minton
      !!
      !! The body's share of the outermost encounter radius of a pair, (G m)**(1/3) (SYMBA_SHELL_G1 dt)**(2/3). A pair is in an
      !! encounter at level L when its separation is below (r1 + r2) RSHELL**L. As (G m1)**(1/3) + (G m2)**(1/3) is at least
      !! (G (m1 + m2))**(1/3), the free-fall time sqrt(r**3 / G(m1 + m2)) at that separation is at least SYMBA_SHELL_G1 times the step
      !! size of the level (Hernandez & Dehnen 2024). Unlike the Hill radius, this does not depend on the body's orbit, which
      !! made the encounter radius of a body on a nearly parabolic orbit so large that the recursion went many levels deeper
      !! than the encounter needed.
      implicit none
      ! Arguments
      real(DP), intent(in) :: Gmass
         !! G * mass of the body
      real(DP), intent(in) :: dt
         !! Step size of the outermost level
      ! Result
      real(DP)             :: r
         !! The body's share of the outermost encounter radius of a pair

      r = max(Gmass, 0.0_DP)**THIRD * (SYMBA_SHELL_G1 * abs(dt))**(2 * THIRD)

   end function symba_util_shell_radius


   pure module function symba_util_shell_radius_pl(self, i) result(r)
      !! author: David A. Minton
      !!
      !! The share of body i of the outermost encounter radius of a pair: the larger of the free-fall radius of
      !! symba_util_shell_radius at the step size dt_shell and SYMBA_RHSCALE Hill radii at the body's distance from the central body
      !! at the start of the step. The free-fall radius keeps SYMBA_SHELL_G1 steps per free-fall time at every level. The Hill
      !! radius keeps the shells from shrinking with the step size: inside the Hill sphere the encountered body's pull is no
      !! longer a small perturbation of the orbit about the central body, and with shells that shrink as dt**(2/3) the error
      !! of an encounter that reaches them is set by SYMBA_SHELL_G1 alone, so it does not converge as the step is reduced. The
      !! Hill radius is taken at the current distance rather than from the semi-major axis, which made the shells of bodies
      !! on wide or nearly parabolic orbits very large. Integrators built on SyMBA may override it to size the encounter
      !! shells another way.
      implicit none
      ! Arguments
      class(symba_pl), intent(in) :: self
         !! SyMBA massive body object
      integer(I4B),    intent(in) :: i
         !! Index of the body
      ! Result
      real(DP)                    :: r
         !! The body's share of the outermost encounter radius of a pair

      ! The free-fall radius costs two powers, so it is kept from symba_util_set_rhill_shell while the mass and step are the same
      if (allocated(self%rshell_ff_gm)) then
         if ((i <= size(self%rshell_ff_gm)) .and. (self%rshell_ff_dt == self%dt_shell)) then
            if (self%rshell_ff_gm(i) == self%Gmass(i)) then
               r = max(self%rshell_ff(i), SYMBA_RHSCALE * self%rhill_shell(i))
               return
            end if
         end if
      end if
      r = max(symba_util_shell_radius(self%Gmass(i), self%dt_shell), SYMBA_RHSCALE * self%rhill_shell(i))

   end function symba_util_shell_radius_pl


   pure module subroutine symba_util_set_rhill_shell(pl, cb, idx)
      !! author: David A. Minton
      !!
      !! Sets the Hill radii that floor the encounter radii of the bodies `idx`, |rh| (G m / 3 G M)**(1/3), from their current
      !! distance from the central body. It is set at the start of each step, and for new bodies when they are made, and
      !! held for the rest of the step, so that the changeover between recursion levels stays the same through a step.
      implicit none
      ! Arguments
      class(symba_pl),        intent(inout) :: pl
         !! SyMBA massive body object
      class(swiftest_cb),     intent(in)    :: cb
         !! Central body
      integer(I4B), dimension(:), intent(in) :: idx
         !! Indices of the bodies to set
      ! Internals
      integer(I4B) :: k, i, n

      ! The cube roots depend only on the masses (and the step), which seldom change, so they are kept between calls, each
      ! with the values it was computed from. A cached value is used only where those match, so it is always the value the
      ! formula would give, even after the bodies are reordered.
      n = pl%nbody
      call size_cache(pl%hill_fac, pl%hill_fac_gm)
      call size_cache(pl%rshell_ff, pl%rshell_ff_gm)
      if (pl%hill_fac_gmcb /= cb%Gmass) then
         pl%hill_fac_gm(:) = -huge(1.0_DP)
         pl%hill_fac_gmcb = cb%Gmass
      end if
      if (pl%rshell_ff_dt /= pl%dt_shell) then
         pl%rshell_ff_gm(:) = -huge(1.0_DP)
         pl%rshell_ff_dt = pl%dt_shell
      end if

      do k = 1, size(idx)
         i = idx(k)
         if (cb%Gmass > 0.0_DP) then
            if (pl%hill_fac_gm(i) /= pl%Gmass(i)) then
               pl%hill_fac(i) = (max(pl%Gmass(i), 0.0_DP) / (3 * cb%Gmass))**THIRD
               pl%hill_fac_gm(i) = pl%Gmass(i)
            end if
            pl%rhill_shell(i) = sqrt(dot_product(pl%rh(:, i), pl%rh(:, i))) * pl%hill_fac(i)
         else
            pl%rhill_shell(i) = 0.0_DP
         end if
         if (pl%rshell_ff_gm(i) /= pl%Gmass(i)) then
            pl%rshell_ff(i) = symba_util_shell_radius(pl%Gmass(i), pl%dt_shell)
            pl%rshell_ff_gm(i) = pl%Gmass(i)
         end if
      end do

      return

   contains

      pure subroutine size_cache(val, key)
         !! Make a cache hold at least the bodies, with any new entries marked as not computed
         implicit none
         real(DP), dimension(:), allocatable, intent(inout) :: val
            !! Cached values
         real(DP), dimension(:), allocatable, intent(inout) :: key
            !! Masses the values were computed from
         real(DP), dimension(:), allocatable :: tmp

         if (.not. allocated(key)) then
            allocate(val(n), key(n))
            key(:) = -huge(1.0_DP)
         else if (size(key) < n) then
            allocate(tmp(n))
            tmp(:) = -huge(1.0_DP)
            tmp(1:size(key)) = key(:)
            call move_alloc(tmp, key)
            allocate(tmp(n))
            tmp(1:size(val)) = val(:)
            call move_alloc(tmp, val)
         end if

         return
      end subroutine size_cache

   end subroutine symba_util_set_rhill_shell


   module subroutine symba_util_set_renc(self, scale)
      !! author: David A. Minton
      !!
      !! Sets the critical radius for encounter given an input recursion depth
      !!
      implicit none
      ! Arguments
      class(symba_pl), intent(inout) :: self
         !! SyMBA massive body object
      integer(I4B), intent(in) :: scale
         !! Current recursion depth
      ! Internals
      integer(I4B) :: i
      real(DP)     :: rshell_irec

      if (self%nbody == 0) return
      associate(pl => self, npl => self%nbody)
         rshell_irec = 1._DP
         do i = 1, scale
            rshell_irec = rshell_irec * RSHELL
         end do
         do i = 1, npl
            pl%renc(i) = pl%shell_radius(i) * rshell_irec
         end do
      end associate

      return
   end subroutine symba_util_set_renc


   pure module function symba_util_collision_radius(self, i, j) result(rlim)
      !! author: David A. Minton
      !!
      !! Returns the separation at which the encountering pair (i, j) is considered to collide: the sum of the radii.
      implicit none
      ! Arguments
      class(symba_pl), intent(in) :: self
         !! SyMBA massive body object
      integer(I4B),    intent(in) :: i, j
         !! Indices of the pair of bodies
      real(DP)                    :: rlim
         !! Separation at which the pair is considered to collide

      rlim = self%radius(i) + self%radius(j)

      return
   end function symba_util_collision_radius


   pure module subroutine symba_util_encounter_pair_gm(self, i, j, Gm_on_i, Gm_on_j, id)
      !! author: David A. Minton
      !!
      !! Returns the G*mass that pulls each body of an encountering pair in the close encounter kicks. In SyMBA the pair
      !! attracts each other by their own masses if they interact at all (swiftest_util_pair_interacts), and the force is
      !! conservative.
      implicit none
      ! Arguments
      class(symba_pl), intent(in)  :: self
         !! SyMBA massive body object
      integer(I4B),    intent(in)  :: i, j
         !! Indices of the pair of bodies
      real(DP),        intent(out) :: Gm_on_i
         !! G*mass whose attraction body i feels from body j
      real(DP),        intent(out) :: Gm_on_j
         !! G*mass whose attraction body j feels from body i
      integer(I4B),    intent(out) :: id
         !! Ledger entry to book the pair's force to if it is not conservative, or 0

      id = 0
      if (swiftest_util_pair_interacts(self%Gmass(i), self%Gmass(j), self%GMtiny, self%GMfull)) then
         Gm_on_i = self%Gmass(j)
         Gm_on_j = self%Gmass(i)
      else
         Gm_on_i = 0.0_DP
         Gm_on_j = 0.0_DP
      end if

      return
   end subroutine symba_util_encounter_pair_gm


   module subroutine symba_util_register_ledger_entries_system(self, param)
      !! author: David A. Minton
      !!
      !! Registers the ledger entries of the processes active in a SyMBA run. SyMBA accounts for the bodies it removes as
      !! collisions (E_collisions) and escapes (GMescape, L_escape, E_untracked), so unlike the other integrators it has no
      !! "discards" entry.
      implicit none
      ! Arguments
      class(symba_nbody_system),  target, intent(inout) :: self
         !! SyMBA nbody_system object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters

      call self%register_force_ledger_entries(param)

      return
   end subroutine symba_util_register_ledger_entries_system


   module subroutine symba_util_setup_initialize_system(self, system_history, param)
      !! author: David A. Minton
      !!
      !! Initialize an SyMBA nbody system from files and sets up the encounter and collision structures
      !!
      implicit none
      ! Arguments
      class(symba_nbody_system), target, intent(inout) :: self
         !! SyMBA nbody_system object
      class(swiftest_storage), allocatable, intent(inout) :: system_history
         !! Stores the system history between output dumps
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: prev_maxid_collision

      ! Call parent method
      associate(nbody_system => self)
         call helio_util_setup_initialize_system(nbody_system, system_history, param)
         call nbody_system%pltp_encounter%setup(0_I8B)
         call nbody_system%plpl_encounter%setup(0_I8B)
         call nbody_system%plpl_collision%setup(0_I8B)
         call nbody_system%pltp_collision%setup(0_I8B)

         prev_maxid_collision = 0_I4B
         if (allocated(nbody_system%collider)) then
            prev_maxid_collision = nbody_system%collider%maxid_collision
            deallocate(nbody_system%collider)
         end if
         select case(param%collision_model)
         case("MERGE")
            allocate(collision_basic :: nbody_system%collider)
         case("BOUNCE")
            allocate(collision_bounce :: nbody_system%collider)
         case("FRAGGLE")
            allocate(collision_fraggle :: nbody_system%collider)
         end select
         call nbody_system%collider%setup(nbody_system, param)
         nbody_system%collider%maxid_collision = prev_maxid_collision

      end associate

      return
   end subroutine symba_util_setup_initialize_system


   module subroutine symba_util_setup_pl(self, n, param)
      !! author: David A. Minton
      !!
      !! Allocate SyMBA test particle structure
      !!
      !! Equivalent in functionality to David E. Kaufmann's Swifter routine symba_util_setup.f90
      implicit none
      ! Arguments
      class(symba_pl), intent(inout) :: self
         !! SyMBA massive body object
      integer(I4B),  intent(in) :: n
         !! Number of particles to allocate space for
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameter

      ! Call allocation method for parent class (helio_pl inherits swiftest_util_setup_pl; pass polymorphic self so dealloc
      ! dispatches to symba_util_dealloc_pl).
      call swiftest_util_setup_pl(self, n, param)
      if (n < 0) return

      allocate(self%levelg(n))
      allocate(self%levelm(n))
      allocate(self%rhill_shell(n))

      self%levelg(:) = -1
      self%levelm(:) = -1
      self%rhill_shell(:) = 0.0_DP
      return
   end subroutine symba_util_setup_pl


   module subroutine symba_util_setup_tp(self, n, param)
      !! author: David A. Minton
      !!
      !! Allocate WHM test particle structure
      !!
      !! Equivalent in functionality to David E. Kaufmann's Swifter routine whm_util_setup.f90
      implicit none
      ! Arguments
      class(symba_tp), intent(inout) :: self
         !! SyMBA test particle object
      integer(I4B), intent(in) :: n
         !! Number of particles to allocate space for
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameter

      !> Call allocation method for parent class (helio_tp inherits swiftest_util_setup_tp; pass polymorphic self so dealloc
      !> dispatches to symba_util_dealloc_tp).
      call swiftest_util_setup_tp(self, n, param)
      if (n < 0) return

      allocate(self%levelg(n))
      allocate(self%levelm(n))

      self%levelg(:) = -1
      self%levelm(:) = -1

      return
   end subroutine symba_util_setup_tp


   module subroutine symba_util_sort_pl(self, sortby, ascending)
      !! author: David A. Minton
      !!
      !! Sort a SyMBA massive body object in-place.
      !! sortby is a string indicating which array component to sort.
      implicit none
      ! Arguments
      class(symba_pl), intent(inout) :: self
         !! SyMBA massive body object
      character(*), intent(in)    :: sortby
         !! Sorting attribute
      logical, intent(in)    :: ascending
         !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      ! Internals
      integer(I4B), dimension(:), allocatable :: ind
      integer(I4B)                        :: direction

      if (self%nbody == 0) return

      if (ascending) then
         direction = 1
      else
         direction = -1
      end if

      associate(pl => self, npl => self%nbody)
         select case(sortby)
         case("levelg")
            call util_sort(direction * pl%levelg(1:npl), ind)
         case("levelm")
            call util_sort(direction * pl%levelm(1:npl), ind)

         case default ! Look for components in the parent class
            call swiftest_util_sort_pl(pl, sortby, ascending)
            return
         end select

         if (.not. swiftest_util_sort_is_identity(ind)) call pl%rearrange(ind)
      end associate
      return
   end subroutine symba_util_sort_pl


   module subroutine symba_util_sort_tp(self, sortby, ascending)
      !! author: David A. Minton
      !!
      !! Sort a SyMBA test particle object in-place.
      !! sortby is a string indicating which array component to sort.
      implicit none
      ! Arguments
      class(symba_tp), intent(inout) :: self
         !! SyMBA test particle object
      character(*), intent(in)  :: sortby
         !! Sorting attribute
      logical, intent(in) :: ascending
         !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      ! Internals
      integer(I4B), dimension(:), allocatable :: ind
      integer(I4B)                        :: direction

      if (self%nbody == 0) return

      if (ascending) then
         direction = 1
      else
         direction = -1
      end if

      associate(tp => self, ntp => self%nbody)
         select case(sortby)
         case("nplenc")
            call util_sort(direction * tp%nplenc(1:ntp), ind)
         case("levelg")
            call util_sort(direction * tp%levelg(1:ntp), ind)
         case("levelm")
            call util_sort(direction * tp%levelm(1:ntp), ind)
         case default ! Look for components in the parent class
            call swiftest_util_sort_tp(tp, sortby, ascending)
            return
         end select

         if (.not. swiftest_util_sort_is_identity(ind)) call tp%rearrange(ind)
      end associate

      return
   end subroutine symba_util_sort_tp


   module subroutine symba_util_sort_rearrange_pl(self, ind)
      !! author: David A. Minton
      !!
      !! Rearrange SyMBA massive body structure in-place from an index list.
      !! This is a helper utility used to make polymorphic sorting work on Swiftest structures.
      implicit none
      ! Arguments
      class(symba_pl), intent(inout) :: self
         !! SyMBA massive body object
      integer(I4B), dimension(:), intent(in) :: ind
         !! Index array used to restructure the body (should contain all 1:n index values in the desired order)

      associate(pl => self, npl => self%nbody)
         call util_sort_rearrange(pl%levelg,     ind, npl)
         call util_sort_rearrange(pl%levelm,     ind, npl)
         call util_sort_rearrange(pl%rhill_shell, ind, npl)
         call swiftest_util_sort_rearrange_pl(pl, ind)
      end associate

      return
   end subroutine symba_util_sort_rearrange_pl


   module subroutine symba_util_sort_rearrange_tp(self, ind)
      !! author: David A. Minton
      !!
      !! Rearrange SyMBA test particle object in-place from an index list.
      !! This is a helper utility used to make polymorphic sorting work on Swiftest structures.
      implicit none
      ! Arguments
      class(symba_tp), intent(inout) :: self
         !! SyMBA test particle object
      integer(I4B), dimension(:), intent(in) :: ind
         !! Index array used to restructure the body (should contain all 1:n index values in the desired order)

      associate(tp => self, ntp => self%nbody)
         call util_sort_rearrange(tp%nplenc, ind, ntp)
         call util_sort_rearrange(tp%levelg, ind, ntp)
         call util_sort_rearrange(tp%levelm, ind, ntp)

         call swiftest_util_sort_rearrange_tp(tp, ind)
      end associate

      return
   end subroutine symba_util_sort_rearrange_tp


   module subroutine symba_util_spill_pl(self, discards, lspill_list, ldestructive)
      !! author: David A. Minton
      !!
      !! Move spilled (discarded) SyMBA massive body particle structure from active list to discard list
      !! Adapted from David E. Kaufmann's Swifter routine whm_discard_spill.f90
      implicit none
      ! Arguments
      class(symba_pl), intent(inout) :: self
         !! SyMBA massive body object
      class(swiftest_body), intent(inout) :: discards
         !! Discarded object
      logical, dimension(:), intent(in) :: lspill_list
         !! Logical array of bodies to spill into the discards
      logical,  intent(in)  :: ldestructive
         !! Logical flag indicating whether or not this operation should alter body by removing the discard list

      ! For each component, pack the discarded bodies into the discard object and do the inverse with the keeps
      !> Spill all the common components
      associate(keeps => self)
         select type(discards)
         class is (symba_pl)
            call util_spill(keeps%levelg, discards%levelg, lspill_list, ldestructive)
            call util_spill(keeps%levelm, discards%levelm, lspill_list, ldestructive)
            call util_spill(keeps%rhill_shell, discards%rhill_shell, lspill_list, ldestructive)

            call swiftest_util_spill_pl(keeps, discards, lspill_list, ldestructive)
         class default
            write(*,*) "Invalid object passed to the spill method. Source must be of class symba_pl or its descendents!"
            call base_util_exit(FAILURE)
         end select
      end associate

      return
   end subroutine symba_util_spill_pl


   module subroutine symba_util_spill_tp(self, discards, lspill_list, ldestructive)
      !! author: David A. Minton
      !!
      !! Move spilled (discarded) SyMBA test particle structure from active list to discard list
      !! Adapted from David E. Kaufmann's Swifter routine whm_discard_spill.f90
      implicit none
      ! Arguments
      class(symba_tp), intent(inout) :: self
         !! SyMBA test particle object
      class(swiftest_body),  intent(inout) :: discards
         !! Discarded object
      logical, dimension(:), intent(in) :: lspill_list
         !! Logical array of bodies to spill into the discards
      logical, intent(in) :: ldestructive
         !! Logical flag indicating whether or not this operation should alter body by removing the discard list

      ! For each component, pack the discarded bodies into the discard object and do the inverse with the keeps
      !> Spill all the common components
      associate(keeps => self)
         select type(discards)
         class is (symba_tp)
            call util_spill(keeps%levelg, discards%levelg, lspill_list, ldestructive)
            call util_spill(keeps%levelm, discards%levelm, lspill_list, ldestructive)

            call swiftest_util_spill_tp(keeps, discards, lspill_list, ldestructive)
         class default
            write(*,*) "Invalid object passed to the spill method. Source must be of class symba_tp or its descendents!"
            call base_util_exit(FAILURE)
         end select
      end associate

      return
   end subroutine symba_util_spill_tp



end submodule s_symba_util
