!-----------------------------------------------------------------------
! $Id$
!-----------------------------------------------------------------------
module p3_diss_sample_test

  ! Description:
  !   Tests the lognormal eddy dissipation rate sampled for P3's turbulent
  !   coalescence.
  !
  !   sample_p3_eddy_diss_rate gives each SILHS sample a dissipation rate with
  !   a given mean and variance of its logarithm. It draws one Latin hypercube
  !   variate per sample and column and uses it at every level. The test
  !   checks the resulting distribution, the stratification, the vertical
  !   overlap and the seeding.

  implicit none

  private

  public :: p3_diss_sample_unit_test

  contains

  !=============================================================================
  function p3_diss_sample_unit_test()

    ! Description:
    !   Sample the dissipation rate for two columns and three levels with
    !   different means and check that:
    !     - with many samples, the sample mean reproduces the requested mean;
    !     - the samples of each column fall one in each of the equal-probability
    !       strata (Latin hypercube) of the lognormal distribution with
    !       variance of ln(dissipation rate) ln(1 + p3_dissp2_on_dissm2);
    !     - a sample has the same ratio to the mean at every level;
    !     - the sample mean approaches the requested mean within a few
    !       standard errors of independent sampling for 10^2, 10^4 and 10^6
    !       samples, and the error shrinks as the number of samples grows;
    !     - the same seed and timestep repeat the samples, and another
    !       timestep changes them;
    !     - a zero variance returns the mean for every sample, and a zero
    !       mean returns zero;
    !     - with the default variance and a mean of 0.01 m^2/s^3, the
    !       CM1 mean reported by H. Morrison, 0.1 m^2/s^3 lies in the upper
    !       tail (exceeded by 0.1% to 1% of samples), as in the LES lognormal
    !       fits of H. Morrison (CLUBB issue #1359).
    !   Returns 0 if all checks pass and 1 otherwise.

    ! References:
    !   None
    !-----------------------------------------------------------------------

    use clubb_precision, only: &
        core_rknd ! Variable(s)

    use p3_microphys_module, only: &
        sample_p3_eddy_diss_rate ! Procedure(s)

    use parameters_microphys, only: &
        p3_dissp2_on_dissm2_default ! Constant(s)

    use mt95, only: &
        genrand_intg ! Type

    use constants_clubb, only: &
        fstderr, & ! Constant(s)
        sqrt_2

    implicit none

    ! Local Constants
    integer, parameter :: &
      nc = 2,         & ! Number of columns [-]
      nz = 3,         & ! Number of levels  [-]
      n_strata = 100, & ! Number of samples for the stratification check [-]
      n_even = 100000   ! Number of samples for the mean and tail checks [-]

    integer, dimension(3), parameter :: &
      n_conv = [ 100, 10000, 1000000 ] ! Numbers of samples for the convergence check [-]

    real( kind = core_rknd ), parameter :: &
      dissp2_on_dissm2 = 1.72_core_rknd, & ! Variance / squared mean of dissipation rate [-]
      tol              = 2.e-3_core_rknd,  & ! Relative tolerance of the mean check        [-]
      n_sigma          = 4.0_core_rknd       ! Allowed sampling error in standard errors   [-]

    real( kind = core_rknd ), parameter :: &
      ln_var = log( 1._core_rknd + dissp2_on_dissm2 ) ! Variance of ln(dissipation rate) [-]

    integer( kind = genrand_intg ), parameter :: &
      lh_seed = 5489 ! Random number generator seed [-]

    integer, parameter :: &
      itime = 7 ! Timestep index used for seeding [-]

    logical, parameter :: &
      l_lh_deterministic_test = .false. ! Use the random Latin hypercube sample under test

    ! Output Variable
    integer :: p3_diss_sample_unit_test ! Returns the exit code of the test

    ! Local Variables
    real( kind = core_rknd ), dimension(nc,nz) :: &
      mean ! Requested mean dissipation rate [m^2/s^3]

    real( kind = core_rknd ), dimension(:,:,:), allocatable :: &
      diss,      & ! Sampled dissipation rates               [m^2/s^3]
      diss_again   ! Samples from a second call             [m^2/s^3]

    real( kind = core_rknd ), dimension(size(n_conv)) :: &
      rel_err ! Largest relative error of the sample mean [-]

    real( kind = core_rknd ) :: &
      sample_mean, & ! Mean of the samples                       [m^2/s^3]
      std_err,     & ! Standard error of independent sampling    [m^2/s^3]
      u,           & ! Uniform variate that gives a sample       [-]
      frac_tail      ! Fraction of samples above 0.1 m^2/s^3     [-]

    integer :: i, k, n, j, s ! Column, level, sample count, run and sample indices

    integer, dimension(n_strata) :: &
      stratum_count ! Number of samples in each stratum [-]

    !----- Begin Code -----

    p3_diss_sample_unit_test = 0

    print *, "=================================================="
    print *, ""
    print *, "Performing P3 dissipation rate sampling test"
    print *, ""
    print *, "=================================================="

    do k = 1, nz
      do i = 1, nc
        mean(i,k) = 1.e-3_core_rknd * i * 10._core_rknd**(k-1)
      end do
    end do

    ! Many samples: the mean of the lognormal
    call sample( n_even, dissp2_on_dissm2, mean, itime )

    do k = 1, nz
      do i = 1, nc

        sample_mean = sum( diss(i,:,k) ) / n_even
        call check( abs( sample_mean / mean(i,k) - 1._core_rknd ) > tol, &
                    'Samples do not reproduce the mean' )

      end do
    end do

    ! Latin hypercube: each column has one sample in each stratum. The
    ! uniform variate of a sample is recovered from the lognormal CDF.
    call sample( n_strata, dissp2_on_dissm2, mean, itime )

    do i = 1, nc
      stratum_count = 0
      do s = 1, n_strata
        u = 0.5_core_rknd * erfc( -( log( diss(i,s,1) / mean(i,1) ) + 0.5_core_rknd * ln_var ) &
                                  / ( sqrt( ln_var ) * sqrt_2 ) )
        j = min( n_strata, max( 1, int( u * n_strata ) + 1 ) )
        stratum_count(j) = stratum_count(j) + 1
      end do
      call check( any( stratum_count /= 1 ), 'Samples do not fill each stratum once' )
    end do

    ! Maximum overlap: the ratio to the mean is the same at every level
    do k = 2, nz
      do s = 1, n_strata
        call check( any( abs( diss(:,s,k) / mean(:,k) / ( diss(:,s,1) / mean(:,1) ) &
                              - 1._core_rknd ) > 10._core_rknd * epsilon( 1._core_rknd ) ), &
                    'Sample differs between levels' )
      end do
    end do

    ! Seeding: the same seed and timestep repeat the samples; another
    ! timestep changes them.
    allocate( diss_again(nc,n_strata,nz) )
    call sample_p3_eddy_diss_rate( nz, nc, n_strata, itime, lh_seed, dissp2_on_dissm2, & ! In
                                   l_lh_deterministic_test, mean,                      & ! In
                                   diss_again )                                          ! Out
    call check( maxval( abs( diss_again - diss ) ) > 0._core_rknd, &
                'Same seed and timestep gave different samples' )

    call sample_p3_eddy_diss_rate( nz, nc, n_strata, itime+1, lh_seed, dissp2_on_dissm2, & ! In
                                   l_lh_deterministic_test, mean,                        & ! In
                                   diss_again )                                            ! Out
    call check( .not. ( maxval( abs( diss_again - diss ) ) > 0._core_rknd ), &
                'Another timestep gave the same samples' )
    deallocate( diss_again )

    ! Convergence: the error of the sample mean stays within the sampling
    ! error of independent samples and shrinks with the number of samples.
    do j = 1, size( n_conv )

      n = n_conv(j)
      call sample( n, dissp2_on_dissm2, mean, itime + j )

      rel_err(j) = 0._core_rknd
      do k = 1, nz
        do i = 1, nc
          sample_mean = sum( diss(i,:,k) ) / n
          std_err = mean(i,k) * sqrt( dissp2_on_dissm2 / n )
          call check( abs( sample_mean - mean(i,k) ) > n_sigma * std_err, &
                      'Sample mean outside the expected sampling error' )
          rel_err(j) = max( rel_err(j), abs( sample_mean / mean(i,k) - 1._core_rknd ) )
        end do
      end do

    end do

    write(*,'(a,3es11.3)') ' Largest relative error of the sample mean for 1e2, 1e4, 1e6 samples:', &
                           rel_err
    call check( rel_err(3) >= rel_err(1), 'Sample mean error did not decrease with sample count' )

    ! A zero variance gives the mean; a zero mean gives zero.
    call sample( 10, 0._core_rknd, mean, itime )
    do k = 1, nz
      do i = 1, nc
        call check( any( abs( diss(i,:,k) / mean(i,k) - 1._core_rknd ) &
                         > epsilon( 1._core_rknd ) ), &
                    'Zero variance did not return the mean' )
      end do
    end do

    call sample( 10, dissp2_on_dissm2, 0._core_rknd * mean, itime )
    call check( any( abs( diss ) > tiny( 1._core_rknd ) ), 'Zero mean did not return zero' )

    ! The default distribution reaches 0.1 m^2/s^3 in its upper tail for a
    ! mean of 0.01 m^2/s^3.
    mean = 0.01_core_rknd
    call sample( n_even, p3_dissp2_on_dissm2_default, mean, itime )
    frac_tail = real( count( diss(1,:,1) > 0.1_core_rknd ), kind = core_rknd ) / n_even
    write(*,'(a,f8.4,a)') ' Default distribution with mean 0.01 m^2/s^3: ', &
                          100._core_rknd * frac_tail, '% of samples exceed 0.1 m^2/s^3'
    call check( frac_tail < 1.e-3_core_rknd .or. frac_tail > 1.e-2_core_rknd, &
                'Default distribution does not reach 0.1 m^2/s^3 in its upper tail' )

    if ( allocated( diss ) ) deallocate( diss )

    if ( p3_diss_sample_unit_test == 0 ) then
      print *, 'Success!'
    end if

    return

  contains

    !===========================================================================
    subroutine sample( n_samples, dissp2_on_dissm2_in, mean_in, itime_in )

      ! Description:
      !   Allocate diss for n_samples samples and fill it with
      !   sample_p3_eddy_diss_rate, seeded from lh_seed and itime_in.
      !-------------------------------------------------------------------------

      implicit none

      integer, intent(in) :: &
        n_samples, & ! Number of samples           [-]
        itime_in     ! Timestep index used for seeding [-]

      real( kind = core_rknd ), intent(in) :: &
        dissp2_on_dissm2_in ! Variance / squared mean of dissipation rate [-]

      real( kind = core_rknd ), dimension(nc,nz), intent(in) :: &
        mean_in ! Mean dissipation rate [m^2/s^3]

      if ( allocated( diss ) ) deallocate( diss )
      allocate( diss(nc,n_samples,nz) )

      call sample_p3_eddy_diss_rate( nz, nc, n_samples, itime_in, lh_seed, dissp2_on_dissm2_in, & ! In
                                     l_lh_deterministic_test, mean_in,                         & ! In
                                     diss )                                                      ! Out

    end subroutine sample

    !===========================================================================
    subroutine check( l_failed, message )

      ! Description:
      !   Record a failed check and print its message.
      !-------------------------------------------------------------------------

      implicit none

      logical, intent(in) :: &
        l_failed ! The checked condition failed

      character(len=*), intent(in) :: &
        message ! Description of the failed check

      if ( l_failed ) then
        write(fstderr,*) 'P3 dissipation rate sampling test failed: ', message
        p3_diss_sample_unit_test = 1
      end if

    end subroutine check

  end function p3_diss_sample_unit_test

end module p3_diss_sample_test
