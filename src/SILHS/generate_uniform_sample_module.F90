!-----------------------------------------------------------------------
!$Id$
!===============================================================================
module generate_uniform_sample_module

  use clubb_precision, only: &
    core_rknd ! Precision

  implicit none

  public :: permute_height_time, rand_permute, rand_uniform_real, generate_uniform_lh_sample, &
            choose_permuted_random, deterministic_uniform_sample

  private ! Default Scope

  ! Positions within a stratum (an interval of (0,1), see deterministic_uniform_sample)
  ! that replace random draws for l_lh_deterministic_test [-]
  real( kind = core_rknd ), parameter, private :: &
    test_uniform_draws(4) = [ 0.125_core_rknd, 0.625_core_rknd, &
                              0.375_core_rknd, 0.875_core_rknd ]

  integer, private :: &
    prior_iter ! Prior iteration number (for diagnostic purposes)
!$omp threadprivate( prior_iter )

  contains

!-----------------------------------------------------------------------
  function rand_uniform_real( )

  ! Description:
  !   Generates a uniformly distributed random real number in the range
  !   (0,1) using the Mersenne Twister random number generator

  ! References:
  !   None
  !-----------------------------------------------------------------------

    use clubb_precision, only: &
      core_rknd        ! Precision

    use mt95, only: &
      genrand_real, &  ! Precision
      genrand_real3    ! Procedure

    use constants_clubb, only: &
      one              ! Constant

    implicit none

    ! Output Variable
    real( kind = core_rknd ) :: &
      rand_uniform_real      ! A randomly distributed real number in the range (0,1)

    ! Local Variable
    real( kind = genrand_real ) :: &
      rand_uniform_real_genrand_real

  !-----------------------------------------------------------------------
    !----- Begin Code -----
    call genrand_real3( rand_uniform_real_genrand_real )

    rand_uniform_real = real( rand_uniform_real_genrand_real, kind=core_rknd )

    ! It is theoretically possible that the resulting real number is equal to
    ! one if core_rknd is not the same as genrand_real. Here, we apply clipping
    ! to prevent the output real number from being exactly equal to one.
    if ( rand_uniform_real >= one ) then
      rand_uniform_real = one - epsilon( rand_uniform_real )
    end if

    return
  end function rand_uniform_real
!-----------------------------------------------------------------------

!-------------------------------------------------------------------------------
  subroutine generate_uniform_lh_sample( iter, num_samples, sequence_length, n_vars, &
                                         l_lh_deterministic_test, &
                                         X_u_one_lev )

  ! Description:
  !   Generates a matrix X that contains a Latin Hypercube sample.
  !   The sample is uniformly distributed.
  ! References:
  ! https://arxiv.org/pdf/1711.03675v1.pdf#nameddest=url:lh_algorithm
  !
  !   See Art B. Owen (2003), ``Quasi-Monte Carlo Sampling,"
  !      a chapter from SIGGRAPH 2003
  !-------------------------------------------------------------------------------

    use clubb_precision, only: &
      core_rknd  ! Precision

    use latin_hypercube_arrays, only: &
      one_height_time_matrix  ! Variable

    use constants_clubb, only: &
      fstderr ! Constant

    implicit none

    ! Local Constants
    logical, parameter :: &
      l_diagnostic_iter_check = .true.  ! Perform check to make sure SILHS is being called
                                        ! correctly

    ! Input Variables
    integer, intent(in) :: &
      iter,            & ! Model iteration number
      num_samples,     & ! `n'  Number of samples generated
      sequence_length, & ! `n_t' Num. random samples before sequence repeats
      n_vars             ! Number of uniform variables to generate

    logical, intent(in) :: &
      l_lh_deterministic_test ! Ordered strata and repeating draws for repeatable testing

    ! Output Variables

    real(kind=core_rknd), intent(out), dimension(num_samples,n_vars) :: &
      X_u_one_lev        ! num_samples by n_vars matrix, X
                         ! each row of which is a n_vars-dimensional sample

    ! Local Variables

    integer :: j, k, nt_repeat, i_rmd

    ! ---- Begin Code ----

    nt_repeat = num_samples * sequence_length

    if ( .not. allocated( one_height_time_matrix ) ) then
      ! If this is first time latin_hypercube_driver is called, then allocate
      ! the one_height_time_matrix and set the prior iteration number for debugging
      ! purposes.
      allocate( one_height_time_matrix(nt_repeat, n_vars) )

      prior_iter = iter

    else if ( l_diagnostic_iter_check .and. sequence_length > 1 ) then
      ! Check for a bug where the iteration number isn't incrementing correctly,
      ! which will lead to improper sampling.

      if ( prior_iter /= iter-1 ) then
        write(fstderr,*) "The iteration number in latin_hypercube_driver is"// &
        " not incrementing properly."
      else
        prior_iter = iter
      end if
    end if ! First call to the driver

    ! Latin hypercube sample generation
    ! Generate one_height_time_matrix, an nt_repeat x pdf_dimarray of random integers
    i_rmd = mod( iter-1, sequence_length )

    if ( i_rmd == 0 ) then
      if ( l_lh_deterministic_test ) then
        ! Repeatable testing only; numerically acceptable sampling is not guaranteed.
        ! Use strata 0, ..., nt_repeat-1 for every variate. Refresh at the start
        ! of each sequence and reuse the first num_samples rows between refreshes.
        do k = 1, n_vars
          do j = 1, nt_repeat
            one_height_time_matrix(j,k) = j - 1
          end do
        end do
      else
        call permute_height_time( nt_repeat, n_vars, &          ! In
                                  one_height_time_matrix )      ! Out
      end if
    end if
    ! End Latin hypercube sample generation

    ! Choose values of sample using permuted vector and random number generator
    do j = 1,num_samples
      do k = 1,n_vars
        if ( l_lh_deterministic_test ) then
          ! Repeatable testing only; numerically acceptable sampling is not guaranteed.
          ! Cycle the offset with the sum of zero-based sample, variate and
          ! timestep indices.
          X_u_one_lev(j,k) = deterministic_uniform_sample( one_height_time_matrix(j,k), nt_repeat, &
                                                    (j-1) + (k-1) + (iter-1) )
        else
          X_u_one_lev(j,k) = choose_permuted_random( nt_repeat, one_height_time_matrix(j,k) )
        end if
      end do
    end do

    return
  end subroutine generate_uniform_lh_sample
!----------------------------------------------------------------------

!----------------------------------------------------------------------
  function choose_permuted_random( nt_repeat, p_matrix_element )

! Description:
!   Chooses a permuted random using the Mersenne Twister algorithm.
!
! References:
!   None
!----------------------------------------------------------------------

    use clubb_precision, only: &
      core_rknd

    use constants_clubb, only: &
      one         ! Constant

    implicit none

    ! Input Variables
    integer, intent(in) :: &
      nt_repeat,        & ! Number of samples before the sequence repeats
      p_matrix_element    ! Permuted integer

    ! Output Variable
    real(kind=core_rknd) :: choose_permuted_random

    ! Local Variable
    real(kind=core_rknd) :: &
      rand ! Random float with a range of (0,1)

    ! ---- Begin Code ----

    rand = rand_uniform_real( )

    choose_permuted_random = (one / real( nt_repeat, kind=core_rknd) ) &
       *( real( p_matrix_element, kind=core_rknd ) + rand )

    return
  end function choose_permuted_random
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
  elemental function deterministic_uniform_sample( stratum, n_strata, i_offset )

  ! Description:
  !   Returns a fixed number in (0,1) for l_lh_deterministic_test, in place of
  !   the random number that choose_permuted_random returns.
  !
  !   Latin hypercube sampling splits (0,1) into n_strata equal intervals, called
  !   strata, and puts one sample in each. Stratum s, counted from 0, is the
  !   interval from s/n_strata to (s+1)/n_strata; with 4 strata, stratum 2 is
  !   (0.5, 0.75). Normally the point within the stratum is random. Here it is
  !
  !     deterministic_uniform_sample = (stratum + offset) / n_strata,
  !
  !   where the offset, the position within the stratum, cycles through 0.125,
  !   0.625, 0.375 and 0.875 as i_offset increases. With 4 strata, stratum 2 and
  !   offset 0.625 give 0.65625. Callers form i_offset from their zero-based loop
  !   indices, so that neighboring samples, levels or variates get different
  !   offsets. For repeatable testing only; the points are not a numerically
  !   acceptable sample.
  !
  ! References:
  !   None
  !-----------------------------------------------------------------------

    use constants_clubb, only: &
      one ! Constant

    implicit none

    !--------------------------- Input Variables ---------------------------
    integer, intent(in) :: &
      stratum,  & ! Interval of (0,1) that holds the point, from 0 to n_strata-1 [-]
      n_strata, & ! Number of equal intervals (strata) that (0,1) is split into [-]
      i_offset    ! Nonnegative index that selects the offset, modulo four [-]

    !--------------------------- Output Variable ---------------------------
    real( kind = core_rknd ) :: &
      deterministic_uniform_sample ! Uniform variate in (0,1) [-]

    !--------------------------- Begin Code ---------------------------

    ! Multiply by the inverse of n_strata, as choose_permuted_random does
    deterministic_uniform_sample = ( one / real( n_strata, kind = core_rknd ) ) &
                            * ( real( stratum, kind = core_rknd ) &
                                + test_uniform_draws(mod( i_offset, 4 ) + 1) )

    return
  end function deterministic_uniform_sample
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
  subroutine permute_height_time( nt_repeat, n_vars, one_height_time_matrix )

  ! Description:
  !   Generates a matrix one_height_time_matrix, which is a nt_repeat x n_vars
  !   matrix whose 1st dimension is random permutations of the integer sequence 
  !   (0,...,nt_repeat-1).

  ! References:
  !   None
  !-----------------------------------------------------------------------

    implicit none

    ! Input Variables

    integer, intent(in) :: &
      nt_repeat,  & ! Total number of sample points before sequence repeats.
      n_vars        ! The number of variates in the uniform sample

    ! Output Variables

    integer, dimension(nt_repeat,n_vars), intent(out) :: &
      one_height_time_matrix ! nt_repeat x n_vars matrix of integers

    ! Local Variables

    integer :: i

    ! Choose elements of one_height_time_matrix, with a random integer LH sample
    ! for each variate
    do i = 1, n_vars
      call rand_permute( nt_repeat, one_height_time_matrix(1:nt_repeat,i) )
    end do

    return
  end subroutine permute_height_time
!------------------------------------------------------------------------

!------------------------------------------------------------------------
  subroutine rand_permute( n, pvect )
  ! Description:
  !   Generates a vector of length n
  !      containing the integers 0, ... , n-1 in random order.
  !   We do not use a new seed.

  ! References:
  !   Follow `Quasi-Monte Carlo sampling' by Art Owen, Section 1.3
  !   He follows, in turn, Luc Devroye 'Non-uniform random ...' (1986)
  !----------------------------------------------------------------------

    use mt95, only: genrand_real3 ! Procedures

    use mt95, only: genrand_real ! Constants

    implicit none

    ! External

    intrinsic :: int

    ! Input Variables

    integer, intent(in) :: n ! Number of elements to permute

    ! Output Variables

    integer, dimension(n), intent(out) :: &
      pvect ! Array of n numbers in random order

    ! Local Variables

    integer j, k, temp

    real(kind=genrand_real) :: rand ! Random float on interval (0,1)

    ! Start with an ordered vector, pvect
    do j=1,n
      pvect(j) = j
    end do

    ! Now re-arrange the elements
    do j=n,2,-1
      temp = pvect(j)
      call genrand_real3( rand ) ! real3 excludes 0 and 1.
      ! choose an element randomly between 1 and j
      k = int( real( j, kind=genrand_real )*rand+1.0_genrand_real )
      ! swap elements j and k
      pvect(j) = pvect(k)
      pvect(k) = temp
    end do

    ! Convert range of array from 1:n to 0:n-1
    do j=1,n
      pvect(j) = pvect(j) - 1
    end do

    return
  end subroutine rand_permute
!------------------------------------------------------------------------

end module generate_uniform_sample_module
