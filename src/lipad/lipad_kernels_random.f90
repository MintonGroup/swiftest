! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad_kernels) s_lipad_kernels_random
   !! author: David A. Minton
   !!
   !! Counter-based random numbers for the LIPAD statistical operators.
   !!
   !! A counter-based generator is a keyed hash: the random bits for counter c and key k are a fixed function of (c, k), and
   !! there is no generator state to carry from one draw to the next. The operators name every deviate they need by the body,
   !! the statistical step, and the event (for example: body 17, step 4000, the third collision with size bin 2), so a
   !! deviate does not depend on how the work is split among threads, on the order bodies are processed, or on how many
   !! deviates were drawn before it. Restarting a run reproduces the same deviates.
   !!
   !! The generator is Philox4x32-10 (Salmon et al. 2011), which passes the TestU01 BigCrush battery. LIPAD itself used a
   !! Mersenne Twister with one shared state, which is not reproducible across thread counts.
   !!
   !! Fortran has no unsigned integers, and signed overflow is not defined, so the 32-bit words are held in 64-bit integers
   !! and the 32 x 32 -> 64 bit products are assembled from 16-bit halves, keeping every intermediate below 2**34.
   !!
   !! Reference:
   !!
   !!    Salmon, J.K., Moraes, M.A., Dror, R.O., Shaw, D.E., 2011. Parallel random numbers: as easy as 1, 2, 3. Proceedings of
   !!       the International Conference for High Performance Computing, Networking, Storage and Analysis (SC11), 16:1-16:12.
   !!       https://doi.org/10.1145/2063384.2063405
contains

   pure module function lipad_kernel_philox4x32(ctr, key) result(bits)
      !! author: David A. Minton
      !!
      !! Philox4x32-10: ten rounds of the Philox bijection of a 128-bit counter under a 64-bit key. The output matches the
      !! known-answer vectors of the Random123 library (checked in tests/lipad/verify_lipad_kernels.f90).
      implicit none
      ! Arguments
      integer(I8B), dimension(4), intent(in) :: ctr
         !! Counter: four words in [0, 2**32)
      integer(I8B), dimension(2), intent(in) :: key
         !! Key: two words in [0, 2**32)
      ! Result
      integer(I8B), dimension(4)             :: bits
         !! Four random words in [0, 2**32)
      ! Internals
      integer(I8B), parameter :: MASK32 = 4294967295_I8B
      integer(I8B), parameter :: M0 = 3528531795_I8B ! 0xD2511F53
      integer(I8B), parameter :: M1 = 3449720151_I8B ! 0xCD9E8D57
      integer(I8B), parameter :: W0 = 2654435769_I8B ! 0x9E3779B9, the golden ratio
      integer(I8B), parameter :: W1 = 3144134277_I8B ! 0xBB67AE85, sqrt(3) - 1
      integer(I4B), parameter :: NROUND = 10
      integer(I8B) :: k0, k1, hi0, lo0, hi1, lo1
      integer(I4B) :: r

      bits(:) = iand(ctr(:), MASK32)
      k0 = iand(key(1), MASK32)
      k1 = iand(key(2), MASK32)
      do r = 1, NROUND
         if (r > 1) then
            k0 = iand(k0 + W0, MASK32)
            k1 = iand(k1 + W1, MASK32)
         end if
         call mulhilo(M0, bits(1), hi0, lo0)
         call mulhilo(M1, bits(3), hi1, lo1)
         bits(:) = [ieor(ieor(hi1, bits(2)), k0), lo1, ieor(ieor(hi0, bits(4)), k1), lo0]
      end do

      return

   contains

      pure subroutine mulhilo(a, b, hi, lo)
         !! author: David A. Minton
         !!
         !! High and low 32-bit words of the 64-bit product of two 32-bit words
         implicit none
         integer(I8B), intent(in)  :: a, b
            !! Two 32-bit words, held in 64-bit integers
         integer(I8B), intent(out) :: hi, lo
            !! High and low 32-bit words of the product
         integer(I8B), parameter :: MASK16 = 65535_I8B
         integer(I8B) :: al, ah, bl, bh, mid, lo_full

         al = iand(a, MASK16)
         ah = ishft(a, -16)
         bl = iand(b, MASK16)
         bh = ishft(b, -16)
         mid = al * bh + ah * bl                              ! < 2**33
         lo_full = al * bl + ishft(iand(mid, MASK16), 16)     ! < 2**33
         lo = iand(lo_full, MASK32)
         hi = iand(ah * bh + ishft(mid, -16) + ishft(lo_full, -32), MASK32)

         return
      end subroutine mulhilo

   end function lipad_kernel_philox4x32


   elemental module function lipad_kernel_uniform53(hi, lo) result(u)
      !! author: David A. Minton
      !!
      !! Uniform deviate in the open interval (0, 1) from two random 32-bit words: 27 bits of one and 26 of the other give the
      !! 53 bits of a double, and the half-step offset keeps both 0 and 1 out of reach.
      implicit none
      ! Arguments
      integer(I8B), intent(in) :: hi
         !! A random word in [0, 2**32), giving the high 27 bits
      integer(I8B), intent(in) :: lo
         !! A random word in [0, 2**32), giving the low 26 bits
      ! Result
      real(DP)                 :: u
         !! Uniform deviate in the open interval (0, 1), with 53 random bits
      ! Internals
      real(DP), parameter :: TWO26 = 67108864.0_DP, TWO53 = 9007199254740992.0_DP

      u = (real(ishft(hi, -5), DP) * TWO26 + real(ishft(lo, -6), DP) + 0.5_DP) / TWO53

      return
   end function lipad_kernel_uniform53

end submodule s_lipad_kernels_random
