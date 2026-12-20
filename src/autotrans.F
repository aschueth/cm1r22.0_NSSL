MODULE autotrans_module

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! LQG storm-centering (automove).  With imove = 1 and automove = 1
! (supercell), 2 (QLCS), 3 (tornado), or 4 (hurricane, untested), a Kalman
! filter estimates the storm's position and motion, and a linear-quadratic
! regulator (LQR) sets umove,vmove every time step to keep the storm near the
! centre of the domain, or a point offset from it (lqg_xoff, lqg_yoff).
! Settings (automove, lqg_sigv2, lqg_delta, lqg_cp_frac, lqg_cp_floor,
! lqg_xoff, lqg_yoff):  README.namelist.  Search for "automove" to
! find the hooks in the rest of the code.  Each step writes one row to
! cm1out_lqg.csv (nothing is printed to the log).
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

use, intrinsic :: iso_fortran_env, only: error_unit

implicit none

private

public autotrans

! log10 of the LQR position weight (qlqr1;  the velocity weight is
! qlqr2 = qlqr1 + lqg_delta, the control weight R_LQR = 1).  With a high
! enough level the gains depend on lqg_delta only:  qlqr1 = 8 is within
! 1e-7 of the limit for lqg_delta >= 1 and dt >= 0.1 s.
real, parameter :: lqg_qlqr1 = 8.0

! automove = 1:  no observation (the centre of the domain is used) unless the
! unsmoothed 2-5 km updraft helicity somewhere in the search window is at
! least this value (m2/s2)
real, parameter :: uh_obs_min = 100.0

! automove = 3:  time (s) between observations.  The Kalman filter only
! predicts in between (the domain motion is still updated every step).
! With dt > tor_obsint there is an observation every step.
real, parameter :: tor_obsint = 0.5

! automove = 3:  vortex centre finding (see tornado_obs):  maximum radius (m)
! and height (m) of the maximum azimuthally averaged tangential wind (the
! radius of maximum wind must be < tor_rcrit), and search radius (m) around
! the minimum surface pressure
real, parameter :: tor_rcrit  =  500.0
real, parameter :: tor_zcrit  =  200.0
real, parameter :: tor_search =  500.0
! first spacing (m) of the coarse-to-fine search, and the number of points
! that are refined at each stage
real, parameter :: tor_dcoarse = 100.0
integer, parameter :: tor_nbest = 3

! automove = 4 (hurricane, UNTESTED):  the same method as automove = 3 with
! the values of CM1's TC centre finder (getcenter in azimavg.F):  time (s)
! between observations, maximum radius (m) and height (m) of the maximum
! azimuthally averaged tangential wind, search radius (m) around the minimum
! surface pressure, and the first spacing (m) of the coarse-to-fine search
! (tor_nbest points are refined at each stage, as for automove = 3)
real, parameter :: hur_obsint  =     60.0
real, parameter :: hur_rcrit   = 150000.0
real, parameter :: hur_zcrit   =   4000.0
real, parameter :: hur_search  =  30000.0
real, parameter :: hur_dcoarse =   6000.0

! cm1r22 port:  the LQG state lives in this module (instead of being passed
! through cm1.F, statpack, writeout, and the restart routines).  It is
! written to / read from restart files (restart_write.F / restart_read.F),
! the stats file (statpack.F), and netcdf output (writeout_nc.F).
logical, public :: restarted_autotrans = .false.
integer, public :: autotrans_step = 0      ! used to be called counter
double precision, public, dimension(4,1) :: X_kal = 0.0d0, X_lqg = 0.0d0
real, public, dimension(4,4) :: P_kal = 0.0
! model time (s) at the start of tracking (the target ramp, lqg_offramp)
double precision, public :: lqg_t0 = 0.0d0
! ground-relative base-state winds (u0,v0 before umove,vmove are subtracted;
! set in base.F)
real, public, allocatable, dimension(:,:,:) :: u0_gr,v0_gr

CONTAINS

  subroutine autotrans(th3d,uf,vf,xh,yh,zh,zf, &
                       ug,vg,u0,ua,u3d,v0,va,v3d,wa,pp3d, &
                       dum2,dum5,dum6,zs,rgzu,rgzv,rds,sigma, &
                       rdsf,sigmaf,dat1,dat2,dat3,reqt, &
                       xfref,yfref,dt,mtime,nstep)

  use misclibs
  use input
  use constants
  use tlm_module, only : tlm_shift

#ifdef MPI
  use mpi
#endif


  implicit none

#ifdef FFTW
  include 'fftw3.f'
#endif
#ifdef MPI
  integer :: mpierr
#endif

  real, intent(in), dimension(ib:ie+1) :: uf
  real, intent(in), dimension(jb:je+1) :: vf
  real, intent(in), dimension(ib:ie) :: xh
  real, intent(in), dimension(jb:je) :: yh
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
  real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: th3d
  real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u0,ua,u3d
  real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v0,va,v3d
  real, intent(inout), dimension(kb:ke) :: ug,vg
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: wa
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: pp3d
  real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum2,dum5,dum6
  real, intent(in), dimension(ib:ie,jb:je) :: zs
  real, intent(in), dimension(itb:ite,jtb:jte) :: rgzu,rgzv
  real, intent(in), dimension(kb:ke) :: rds,sigma
  real, intent(in), dimension(kb:ke+1) :: rdsf,sigmaf
  real, intent(inout), dimension(ni+1,nj+1) :: dat1
  real, intent(inout), dimension(d2i,d2j) :: dat2
  real, intent(inout), dimension(d3i,d3j,0:d3n-1) :: dat3 ! JESSMCDO changed d3n to 0:d3n-1
  integer, intent(inout), dimension(d3t) :: reqt
  real, intent(in), dimension(1-ngxy:nx+ngxy+1) :: xfref
  real, intent(in), dimension(1-ngxy:ny+ngxy+1) :: yfref
  real, intent(in) :: dt
  double precision, intent(in) :: mtime
  integer, intent(in) :: nstep

  ! Persistent LQG state passed in/out via CM1 restart infrastructure.
  ! These MUST remain 4x4 and 4x1 even for the 1D QLCS case, because
  ! other subroutines depend on these exact shapes.

  integer :: i,j,k

  real, dimension(ib:ie,jb:je) :: uhel

  ! Whole-domain work arrays (gathered fields):  allocated once, on myid=0
  ! only (as automatic arrays they took about 48 bytes per horizontal grid
  ! point of stack on every process, every step)
  double precision, allocatable, save :: fixgrid(:,:), uhelsmth(:,:), flattened_array(:)
  double complex, allocatable, save :: fourier_data(:,:), convolved_DK(:,:), fourier_krnl(:,:)
  double precision, allocatable :: krnl(:,:)
  integer*8, save :: plandatar2c,plandatac2r
  integer*8 :: plankrnlr2c

  real, save :: old_dt
  real :: sigma_gauss, truncate
  real :: smth_thresh, uh_wmax
  real :: WxCi, WxCj, Weights, wci, wcj, wcx, wcy
  integer :: in1, ip1, jn1, jp1
  real :: tempvar, cp_threshold
  real, dimension(nx) :: xmean
  real, dimension(nx) :: xc   ! x of the cell centres (whole domain)
  real, dimension(ny) :: yc   ! y of the cell centres (whole domain)
  real :: xdc, ydc            ! target:  centre of the domain + lqg_xoff,lqg_yoff
  real :: udc, vdc            ! velocity of the target (relative to the domain)
  real :: xcen, ycen          ! centre of the domain
  real :: framp, dframp       ! target ramp (0 to 1) and its rate (1/s)
  double precision :: sramp
  double precision, parameter :: pid = 3.14159265358979323846d0
  integer :: idx
  real :: vtmax, rtmax, ppmin
  logical :: have_obs         ! is there an observation on this step?
  double precision :: teps

  ! for the sidecar csv file (cm1out_lqg.csv):
  real :: obs_ok, obs_aux1, obs_aux2, obs_aux3
  real :: obsint              ! automove = 3, 4:  time (s) between observations
  double precision, dimension(4,1) :: X_prior
  real :: unew, vnew          ! new umove, vmove (single precision)

  double precision, save :: sigv           ! Kalman acceleration-noise variance (m2 s-4)
  double precision, dimension(4,2) :: K_used   ! Kalman gain applied this step (csv)

  !-------------------------------------------------------------------------
  ! 2D LQG variables  (supercell, automove == 1;  tornado, automove == 3;
  !                   hurricane, automove == 4)
  ! State: X = [x, y, u, v]^T
  !-------------------------------------------------------------------------
  ! Kalman filter
  real, save, dimension(4,4) :: P_kalman   ! steady-state error covariance (output only)
  double precision, save, dimension(4,4) :: A          ! state transition matrix
  double precision, save, dimension(2,4) :: H_kalman   ! observation matrix
  double precision, save, dimension(4,2) :: K_kalman   ! Kalman gain (steady state)
  double precision, save, dimension(4,1) :: X_kalman   ! state estimate
  double precision, save, dimension(2,1) :: Z_kalman   ! observation vector

  ! LQR controller
  double precision, save, dimension(2,4) :: K_LQR   ! LQR gain matrix
  double precision, save, dimension(4,2) :: B_LQR   ! Control-Input matrix
  double precision, save, dimension(4,1) :: X_LQR   ! Current state vector
  double precision, save, dimension(4,1) :: E_LQR   ! Error matrix (position and velocity)
  double precision, save, dimension(2,1) :: U_LQR   ! Control matrix (acceleration)

  !-------------------------------------------------------------------------
  ! 1D LQG variables  (QLCS, automove == 2)
  ! State: X_1d = [x, u]^T
  ! All variable names mirror their 2D counterparts with a "_1d" suffix.
  !-------------------------------------------------------------------------
  ! Kalman filter (1D)
  real, save, dimension(2,2) :: P_kalman_1d   ! steady-state error covariance (output only)
  double precision, save, dimension(2,2) :: A_1d          ! state transition matrix
  double precision, save, dimension(1,2) :: H_kalman_1d   ! observation matrix (x only)
  double precision, save, dimension(2,1) :: K_kalman_1d   ! Kalman gain (steady state)
  double precision, save, dimension(2,1) :: X_kalman_1d   ! state estimate [x, u]
  double precision, save, dimension(1,1) :: Z_kalman_1d   ! observation (x position only)

  ! LQR controller (1D)
  double precision, save, dimension(1,2) :: K_LQR_1d   ! LQR gain matrix
  double precision, save, dimension(2,1) :: B_LQR_1d   ! Control-Input matrix
  double precision, save, dimension(2,1) :: X_LQR_1d   ! Current state vector
  double precision, save, dimension(2,1) :: E_LQR_1d   ! Error matrix (position and velocity)
  double precision, save, dimension(1,1) :: U_LQR_1d   ! Control matrix (acceleration)


  !=========================================================================
  ! CONFIGURATION
  !=========================================================================

  ! Simulation type selector for automove values:
  !   1 = Supercell  (2D LQG, UH centroid tracking)
  !   2 = QLCS       (1D LQG, cold-pool edge tracking)
  !   3 = Tornado    (2D LQG, maximum azimuthally averaged tangential
  !                   velocity near the minimum surface pressure)
  !   4 = Hurricane  (as 3, with TC-scale radii;  UNTESTED:  it has not
  !                   been run, and likely needs its own tuning)

  obsint = tor_obsint
  if( automove.eq.4 ) obsint = hur_obsint

  ! the target position of the storm (relative to the domain):  the centre
  ! of the domain, moved by lqg_xoff,lqg_yoff (automove = 2:  x only).  The
  ! offset is ramped in over lqg_offramp s from the start of tracking (lqg_t0,
  ! in the restart files):  framp = (1-cos(pi*s))/2, s = (mtime-lqg_t0)/
  ! lqg_offramp, so the target starts at the centre (where the storm is
  ! expected) and its velocity udc,vdc starts and ends at zero.  The target
  ! is also the first guess of the storm's position and the observation when
  ! no storm is found.
  xcen = 0.5*(xfref(1)+xfref(nx+1))
  ycen = 0.5*(yfref(1)+yfref(ny+1))
  if( autotrans_step.eq.0 )then
    lqg_t0 = mtime
    if( automove.ne.2 )then
      xdc = xcen + lqg_xoff
      ydc = ycen + lqg_yoff
    else
      xdc = xcen + lqg_xoff
      ydc = ycen
    endif
    if( xdc.le.xfref(1) .or. xdc.ge.xfref(nx+1) .or.  &
        ydc.le.yfref(1) .or. ydc.ge.yfref(ny+1) .or. lqg_offramp.lt.0.0 )then
      if( myid.eq.0 )then
        print *
        print *,'  automove:  the target (domain centre + lqg_xoff,lqg_yoff) must be inside the'
        print *,'  domain, and lqg_offramp >= 0'
        print *,'    lqg_xoff,lqg_yoff,lqg_offramp = ',lqg_xoff,lqg_yoff,lqg_offramp
        print *
      endif
      call stopcm1
    endif
  endif
  framp = 1.0
  dframp = 0.0
  if( lqg_offramp.gt.0.0 )then
    sramp = (mtime-lqg_t0)/dble(lqg_offramp)
    if( sramp.lt.1.0d0 )then
      sramp = max(sramp,0.0d0)
      framp  = real( 0.5d0*(1.0d0-cos(pid*sramp)) )
      dframp = real( 0.5d0*pid*sin(pid*sramp)/dble(lqg_offramp) )
    endif
  endif
  xdc = xcen + lqg_xoff*framp
  udc = lqg_xoff*dframp
  ydc = ycen
  vdc = 0.0
  if( automove.ne.2 )then
    ydc = ycen + lqg_yoff*framp
    vdc = lqg_yoff*dframp
  endif

  ! for the situation where we are restarting a cooked boundary layer equation and starting autotrans on a restart but with no storm existing
  if (autotrans_step .eq. 0) then
    restarted_autotrans = .false.
  endif

  !=========================================================================
  ! INITIALISATION  (run at t=0 or immediately after a restart)
  !=========================================================================
  if ((autotrans_step .eq. 0) .OR. (restarted_autotrans)) then
    ! cm1r22 port:  explicit zero start of the controller state (in r21.1 these
    ! 'save' arrays were not initialized; gfortran starts them at zero).
    ! A restart (below) overwrites them from X_lqg.
    X_LQR = 0.0
    X_LQR_1d = 0.0

    ! tuning for this mode (namelist lqg_sigv2, lqg_delta)
    sigv = 10.0d0**dble(lqg_sigv2(automove))

    if( myid.eq.0 )then
      if( .not. allocated(fixgrid) ) allocate( fixgrid(nx,ny) )
    endif

    if (automove .ne. 2)then

      !-- FFT plans and Gaussian kernel (supercell only, myid=0 only) ------
      if( automove.eq.1 .and. myid.eq.0 )then
        if( .not. allocated(uhelsmth) )then
          allocate( uhelsmth(nx,ny) )
          allocate( flattened_array(nx*ny) )
          allocate( fourier_data(nx/2+1,ny) )
          allocate( convolved_DK(nx/2+1,ny) )
          allocate( fourier_krnl(nx/2+1,ny) )
          allocate( krnl(nx,ny) )

#ifdef FFTW
          call dfftw_plan_dft_r2c_2d(plandatar2c,nx,ny,fixgrid,fourier_data,FFTW_ESTIMATE)!plan for fourier trasform of data
          call dfftw_plan_dft_c2r_2d(plandatac2r,nx,ny,convolved_DK,uhelsmth,FFTW_ESTIMATE)!plan for inverse fourier trasform of data
          call dfftw_plan_dft_r2c_2d(plankrnlr2c,nx,ny,krnl,fourier_krnl,FFTW_ESTIMATE)
#endif

          !create gaussian krnl the size of the domain
          sigma_gauss = 5000.0/dx
          truncate = 4
          call gaussian_krnl(sigma_gauss, krnl, truncate)
#ifdef FFTW
          call dfftw_execute_dft_r2c(plankrnlr2c,krnl,fourier_krnl)
          call dfftw_destroy_plan(plankrnlr2c)
#endif
          deallocate( krnl )
        endif
      endif

        !======================================================================
        ! 2D KALMAN FILTER INITIALISATION  (supercell, tornado)
        !======================================================================

        !-- Observation matrix H: maps [x,y,u,v] x [1 0 0 0] -> [x,y] -------------------
        !                                          [0 1 0 0]
        H_kalman = 0.0
        H_kalman(1,1) = 1.0
        H_kalman(2,2) = 1.0

        !-- Initial state estimate:  the storm at the target -----------------
        X_kalman      = 0.0
        X_kalman(1,1) = xdc
        X_kalman(2,1) = ydc
        X_kalman(3,1) = umove
        X_kalman(4,1) = vmove

        !======================================================================
        ! 2D LQR CONTROLLER INITIALISATION  (supercell, tornado)
        !======================================================================

        ! (A, B_LQR, K_kalman, P_kalman, K_LQR depend on dt and on the
        !  tuning:  see set_lqg_dt, below)

        if( .not. restarted_autotrans )then
          !-- Start of tracking (cold start, or a restart of a run without
          !   tracking)
          !   automove=1:  domain motion = 2/3 of the 0-6 km mean wind
          !                (Flournoy et al. 2021)
          !   automove=3,4:  domain motion = umove,vmove (namelist)
          if( automove.eq.1 ) call start_motion_supercell(u0,ua,u3d,v0,va,v3d,ug,vg,sigmaf)
          X_kalman(3,1) = umove
          X_kalman(4,1) = vmove
          X_LQR(3,1) = umove
          X_LQR(4,1) = vmove
        else
          !-- Read in data from restart file
          ! (P_kalman is the steady state, recomputed in set_lqg_dt)
          X_kalman = X_kal
          X_LQR = X_lqg
          umove = X_lqg(3,1)
          vmove = X_lqg(4,1)
          restarted_autotrans = .false.
        endif

    elseif ( automove .eq.2 ) then

        !======================================================================
        ! 1D KALMAN FILTER INITIALISATION  (QLCS)
        !======================================================================

        !-- Observation matrix H: maps [x,u] x [1 0 0 0] -> [x] -------------------
        !
        H_kalman_1d = 0.0
        H_kalman_1d(1,1) = 1.0

        !-- Initial state estimate -------------------------------------------
        X_kalman_1d      = 0.0
        X_kalman_1d(1,1) = xdc
        X_kalman_1d(2,1) = umove

        !======================================================================
        ! 1D LQR CONTROLLER INITIALISATION  (QLCS)
        !======================================================================

        ! (A_1d, B_LQR_1d, K_kalman_1d, P_kalman_1d, K_LQR_1d depend on dt
        !  and on the tuning:  see set_lqg_dt, below)

        !-- Read in data from restart file
        if( restarted_autotrans )then

          X_kalman_1d(1,1) = X_kal(1,1)
          X_kalman_1d(2,1) = X_kal(3,1)

          X_LQR_1d(1,1) = X_lqg(1,1)
          X_LQR_1d(2,1) = X_lqg(3,1)

          umove = X_lqg(3,1)

          restarted_autotrans = .false.

        endif

    endif ! automove

    call set_lqg_dt
    old_dt = dt

  endif !autotrans_step 0 or restarted

  ! adaptive time step:  rebuild the dt-dependent matrices (and the LQR gain)
  if( dt.ne.old_dt ) call set_lqg_dt

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! START OF TIME LOOP
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if (autotrans_step.ge.5)then

  obs_aux3 = 0.0

  have_obs = .true.
  if( automove.ge.3 )then
    ! an observation when this step (mtime-dt to mtime) reaches a multiple of
    ! obsint.  This depends only on mtime and dt, so restarts need no
    ! extra information.  (teps:  for roundoff in mtime)
    teps = 0.01d0*dble(dt)
    have_obs = floor( (mtime+teps)/dble(obsint) ) .gt.  &
               floor( (mtime-dble(dt)+teps)/dble(obsint) )
  endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! OBS SECTION
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !SUPERCELL
    IF (automove .eq. 1) THEN
      ! sigma defined in param.F, make sure to call this after that
      call calcuh(uf,vf,zh,zf,ua,va,wa,uhel,dum2,dum5,dum6, &
                zs,rgzu,rgzv,rds,sigma,rdsf,sigmaf)

      call gather(uhel(ib,jb),dat1(1,1),dat2(1,1),dat3(1,1,0),reqt)

      if( myid.eq.0)then

        do i=1,nx
          xc(i) = 0.5*(xfref(i)+xfref(i+1))
        enddo
        do j=1,ny
          yc(j) = 0.5*(yfref(j)+yfref(j+1))
        enddo

        ! the gathered field (the first nx*ny values of dat2, in (nx,ny) order)
        call grid_to_dp(dat2,fixgrid)

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !This convolves a Gaussian kernel (defined above) with the raw UH field
        !fourier transform fixgrid (UH field)
#ifdef FFTW
        call dfftw_execute_dft_r2c(plandatar2c,fixgrid,fourier_data)
#endif

        !convolve the krnl and the data (convolution theorem)
        convolved_DK = fourier_data * fourier_krnl

        ! (the kernel is centred on index (1,1), wrapped periodically, so the
        ! smoothed field stays on the cell-centre points of the UH field; no
        ! FFT shift is needed)

        !inverse fourier transform back to normal space
#ifdef FFTW
        call dfftw_execute_dft_c2r(plandatac2r,convolved_DK,uhelsmth)
#endif

        uhelsmth = uhelsmth/(nx*ny) ! normalize data

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !This calculates the weighted centroid of the smoothed UH above its
        !99.75th percentile, in a 20 km x 20 km window around the estimated
        !storm position

        WxCi = 0 !float
        WxCj = 0 !float
        Weights = 0 !float
        uh_wmax = 0.0

        flattened_array = pack(uhelsmth,.true.)
        call quicksort(flattened_array)
        smth_thresh = flattened_array(INT(0.9975*nx*ny))
        do i=1,nx
            do j=1,ny
                ! Old version was kalman position - umdt, LQR is now the umdt
                ! (UH and its smoothed field are at cell centres)
                IF( (xc(i)>X_kalman(1,1)-X_LQR(1,1)-10000).AND.(xc(i)<X_kalman(1,1)-X_LQR(1,1)+10000)) THEN
                    IF( (yc(j)>X_kalman(2,1)-X_LQR(2,1)-10000).AND.(yc(j)<X_kalman(2,1)-X_LQR(2,1)+10000)) THEN
                        uh_wmax = max( uh_wmax , sngl(fixgrid(i,j)) )
                        IF( uhelsmth(i,j) >= (smth_thresh)) THEN !was 10 for absolute magnitude
                            WxCi = WxCi + (uhelsmth(i,j)*i)
                            WxCj = WxCj + (uhelsmth(i,j)*j)
                            Weights = Weights + uhelsmth(i,j)
                        ENDIF
                    ENDIF
                ENDIF
            enddo
        enddo

        !If there is no UH greater than threshold, or the (unsmoothed) UH in
        !the window is everywhere below uh_obs_min, then the observation is
        !the target (the center of the domain + lqg_xoff,lqg_yoff)
        obs_aux1 = smth_thresh
        obs_aux2 = Weights
        obs_aux3 = uh_wmax
        IF( ((WxCi.eq.0).AND.(Weights.eq.0)) .OR. (uh_wmax.lt.uh_obs_min) ) THEN
          obs_ok = 0.0
          wcx = xdc
          wcy = ydc
        ELSE
          obs_ok = 1.0
          wci = WxCi/Weights !float
          wcj = WxCj/Weights !float
          ! interpolate the (fractional) cell index to x,y of the cell centres
          in1 = min(max(FLOOR(wci),1),nx-1)
          ip1 = in1+1
          wcx = xc(in1) + (wci-in1)*(xc(ip1)-xc(in1))
          jn1 = min(max(FLOOR(wcj),1),ny-1)
          jp1 = jn1+1
          wcy = yc(jn1) + (wcj-jn1)*(yc(jp1)-yc(jn1))
        ENDIF

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !added intertial reference frame location to the relative observation location to get storm position observation in ground-relative coordinates
        Z_kalman(1,1)=wcx+X_LQR(1,1)
        Z_kalman(2,1)=wcy+X_LQR(2,1)
      endif ! myid=0
#ifdef MPI
call MPI_BCAST(Z_kalman,2,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpierr)! send observations to all processes
#endif

    !TORNADO, HURRICANE
    ELSEIF (automove .ge. 3 .and. .not. have_obs) THEN

      ! between observations (prediction only):  obs_ok = -1 in the csv file
      obs_ok = -1.0
      obs_aux1 = 0.0
      obs_aux2 = 0.0
      Z_kalman = 0.0

    ELSEIF (automove .ge. 3) THEN

      ! (all processes take part, and all get the result)
      call tornado_obs(xh,yh,xfref,yfref,ua,va,pp3d,sigma,wcx,wcy,vtmax,rtmax,ppmin,obs_ok)

      obs_aux1 = vtmax
      obs_aux2 = rtmax
      obs_aux3 = ppmin
      IF( obs_ok.lt.0.5 )THEN
        ! no cyclonic circulation:  the observation is the target
        wcx = xdc
        wcy = ydc
      ENDIF

      !added intertial reference frame location to the relative observation location to get storm position observation in ground-relative coordinates
      Z_kalman(1,1)=wcx+X_LQR(1,1)
      Z_kalman(2,1)=wcy+X_LQR(2,1)

    ENDIF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! CALC
    IF (automove .ne. 2) THEN

      ! predict (constant velocity over this step)
      X_kalman = MATMUL(A,X_kalman)
      X_prior = X_kalman

      IF( have_obs )THEN
        ! update with the steady-state gain
        X_kalman = MATMUL(K_kalman,(Z_kalman-MATMUL(H_kalman,X_kalman))) + X_kalman
        K_used = K_kalman
      ELSE
        ! no observation on this step:  the estimate is the prediction
        K_used = 0.0
      ENDIF

      ! End of Kalman filter calculations

      !positional and velocity error between the reference frame and the state estimation
      E_LQR = X_LQR - X_kalman
      ! the target is the storm at xdc,ydc (the centre of the domain, not 0
      ! with iorigin = 1, + lqg_xoff,lqg_yoff):  X_LQR, the domain's
      ! displacement, follows the storm position relative to the target
      E_LQR(1,1) = E_LQR(1,1) + xdc
      E_LQR(2,1) = E_LQR(2,1) + ydc
      ! (and the domain's velocity follows the storm's less the target's)
      E_LQR(3,1) = E_LQR(3,1) + udc
      E_LQR(4,1) = E_LQR(4,1) + vdc

      !acceleration calculated by the LQR controller needed to optimally reduce the error e
      U_LQR = matmul(-K_LQR,E_LQR)

      !apply control acceleration to X_LQR for resultant reference frame
      X_LQR = matmul(A,X_LQR) + matmul(B_LQR,U_LQR)


      ! new domain motion, rounded to the model's (single) precision;  the
      ! winds are shifted by exactly the change in umove,vmove
      unew = real(X_LQR(3,1))
      vnew = real(X_LQR(4,1))

      ! (u0,v0 on the whole array, all levels, ghost cells too)
      u0 = u0_gr - unew
      v0 = v0_gr - vnew
      do k=1,nk
        do j=jb,je
          do i=ib,ie+1
            ua(i,j,k) = ua(i,j,k) + (umove - unew)
            u3d(i,j,k) = u3d(i,j,k) + (umove - unew)
          enddo
        enddo
        do j=jb,je+1
          do i=ib,ie
            va(i,j,k) = va(i,j,k) + (vmove - vnew)
            v3d(i,j,k) = v3d(i,j,k) + (vmove - vnew)
          enddo
        enddo
        ! geostrophic wind is relative to the domain, too
        ug(k) = ug(k) + (umove - unew)
        vg(k) = vg(k) + (vmove - vnew)
      enddo


      call tlm_shift(umove-unew,vmove-vnew)
      umove = unew
      vmove = vnew


      X_kal = X_kalman
      P_kal = P_kalman
      X_lqg = X_LQR

      if( myid.eq.0 ) call lqg_csv(nstep,mtime,dt,obs_ok,Z_kalman(1,1),Z_kalman(2,1),obs_aux1,obs_aux2,obs_aux3,  &
                                   X_prior,X_kalman,P_kalman,K_used,K_LQR(1,1),K_LQR(1,3),X_LQR,         &
                                   U_LQR(1,1),U_LQR(2,1))

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !QLCS
    ELSEIF (automove .eq. 2) THEN !QLCS

      ! creates full grid in dat2. ONLY sends data to myid=0
      call gather(th3d(ib,jb,1),dat1(1,1),dat2(1,1),dat3(1,1,0),reqt)

      !!!!!
      if( myid.eq.0 )then ! only here can you access dat2

        ! the gathered field (the first nx*ny values of dat2, in (nx,ny) order)
        call grid_to_dp(dat2,fixgrid)

        ! find the mean in the x direction
        do i=1, nx
          tempvar= 0.0
          do j=1, ny
             tempvar = tempvar+ fixgrid(i,j)
          enddo
          xmean(i) = tempvar/float(ny)
        enddo

        do i=1, nx
          xmean(i) = xmean(i) - xmean(nx)
        enddo

        ! cold-pool threshold:  fixed (-4 K), or (lqg_cp_frac > 0) a fraction
        ! of the coldest along-line mean theta' anywhere in the domain, no
        ! weaker than -lqg_cp_floor (so that a weak or absent cold pool is
        ! not tracked)
        IF( lqg_cp_frac.gt.0.0 )THEN
          tempvar = xmean(1)
          do i=2, nx
            tempvar = min(tempvar,xmean(i))
          enddo
          cp_threshold = min( lqg_cp_frac*tempvar , -lqg_cp_floor )
        ELSE
          cp_threshold = -4.0
        ENDIF

        ! easternmost column at or below the threshold within 10 km of the estimated position
        idx = 0

        do i=1, nx
          ! column (cell centre) within 10 km of the estimated position
          ! relative to the domain
          IF( (ABS(0.5*(xfref(i)+xfref(i+1))-(X_kalman_1d(1,1)-X_LQR_1d(1,1)))<=10000).AND.(xmean(i)<=cp_threshold) ) THEN
            idx = i
          ENDIF
        enddo
        obs_ok = 0.0
        if( idx.gt.0 ) obs_ok = 1.0
        obs_aux1 = real(idx)
        obs_aux2 = cp_threshold
        IF( idx.eq.0 )THEN
          ! no column meets the cold-pool threshold:  the observation is the
          ! target (as for the supercell case without UH)
          Z_kalman_1d(1,1) = xdc + X_LQR_1d(1,1)
        ELSE
          Z_kalman_1d(1,1) = 0.5 * (xfref(idx) + xfref(idx+1)) + X_LQR_1d(1,1)
        ENDIF
      endif !myid=0
#ifdef MPI
call MPI_BCAST(Z_kalman_1d,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpierr)! send observations to all processes
#endif


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! CALC
      X_kalman_1d = MATMUL(A_1d,X_kalman_1d)
      X_prior = 0.0
      X_prior(1,1) = X_kalman_1d(1,1)
      X_prior(3,1) = X_kalman_1d(2,1)


      ! update with the steady-state gain
      X_kalman_1d = MATMUL(K_kalman_1d,(Z_kalman_1d-MATMUL(H_kalman_1d,X_kalman_1d))) + X_kalman_1d

      ! End of Kalman filter calculations

      E_LQR_1d = X_LQR_1d - X_kalman_1d
      ! (relative to the target, as for the 2D controller)
      E_LQR_1d(1,1) = E_LQR_1d(1,1) + xdc
      E_LQR_1d(2,1) = E_LQR_1d(2,1) + udc

      U_LQR_1d = matmul(-K_LQR_1d,E_LQR_1d)

      X_LQR_1d = matmul(A_1d,X_LQR_1d) + matmul(B_LQR_1d,U_LQR_1d)


      ! new domain motion, rounded to the model's (single) precision
      unew = real(X_LQR_1d(2,1))

      u0 = u0_gr - unew
      do k=1,nk
        do j=jb,je
          do i=ib,ie+1
            ua(i,j,k) = ua(i,j,k) + (umove - unew)
            u3d(i,j,k) = u3d(i,j,k) + (umove - unew)
          enddo
        enddo
        ug(k) = ug(k) + (umove - unew)
      enddo


      call tlm_shift(umove-unew,0.0)
      umove = unew


      X_kal(1,1) = X_kalman_1d(1,1)
      X_kal(3,1) = X_kalman_1d(2,1)

      P_kal(1,1) = P_kalman_1d(1,1)
      P_kal(1,3) = P_kalman_1d(2,1)
      P_kal(3,1) = P_kalman_1d(1,2)
      P_kal(3,3) = P_kalman_1d(2,2)

      X_lqg(1,1) = X_LQR_1d(1,1)
      X_lqg(3,1) = X_LQR_1d(2,1)

      if( myid.eq.0 )then
        ! (x,u of the 1D filter in the x,u slots of the 4-element columns)
        K_used = 0.0
        K_used(1,1) = K_kalman_1d(1,1)
        K_used(3,1) = K_kalman_1d(2,1)
        call lqg_csv(nstep,mtime,dt,obs_ok,Z_kalman_1d(1,1),0.0d0,obs_aux1,obs_aux2,obs_aux3,  &
                     X_prior,X_kal,P_kal,K_used,K_LQR_1d(1,1),K_LQR_1d(1,2),X_lqg, &
                     U_LQR_1d(1,1),0.0d0)
      endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    ENDIF !automove

  endif !counter = 5
  old_dt = dt
  autotrans_step = autotrans_step + 1

  CONTAINS

    !-----------------------------------------------------------------------
    ! The matrices that depend on the time step (dt) and on the tuning:
    ! called at the start of tracking (and after a restart) and whenever dt
    ! changes (adapt_dt = 1).  x and y are independent and identical.
    !   - A, B:  constant-velocity model over one step.
    !   - Kalman filter:  steady-state gain [alpha, beta/T] and covariance
    !     for the time T between observations (dt;  max(dt,obsint) for
    !     automove = 3, 4), acceleration-noise variance sigv, R = 1.
    !   - LQR:  exact steady-state gain [k1, k2] for one step dt, weights
    !     10**lqg_qlqr1, 10**(lqg_qlqr1+lqg_delta), R_LQR = 1.
    ! Everything depends only on (sigv, lqg_delta, dt, obsint), so restarts
    ! are exact without the covariance in the restart file.
    !-----------------------------------------------------------------------

    subroutine set_lqg_dt
    implicit none
    double precision :: dtd,tobs,alpha,beta,k1,k2,qx,qv
    double precision, dimension(2,2) :: P1

    dtd  = dble(dt)
    tobs = dtd
    if( automove.ge.3 ) tobs = max(dtd,dble(obsint))
    call kalman_gains_cf(sigv,1.0d0,tobs,alpha,beta,P1)
    qx = 10.0d0**dble(lqg_qlqr1)
    qv = 10.0d0**(dble(lqg_qlqr1)+dble(lqg_delta(automove)))
    call lqr_gain_cf(qx,qv,1.0d0,dtd,k1,k2)

    if( automove.ne.2 )then

        !-- State transition matrix A: constant-velocity kinematic model ------
        A      = 0.0
        A(1,1) = 1.0
        A(2,2) = 1.0
        A(3,3) = 1.0
        A(4,4) = 1.0

        A(1,3) = dtd
        A(2,4) = dtd

        !-- Control input matrix B ----------
        B_LQR      = 0.0
        B_LQR(1,1) = 0.5d0 * dtd * dtd
        B_LQR(2,2) = 0.5d0 * dtd * dtd
        B_LQR(3,1) = dtd
        B_LQR(4,2) = dtd

        !-- Kalman gain and steady-state covariance (layout [x,y,u,v]) ------
        K_kalman      = 0.0
        K_kalman(1,1) = alpha
        K_kalman(2,2) = alpha
        K_kalman(3,1) = beta/tobs
        K_kalman(4,2) = beta/tobs

        P_kalman      = 0.0
        P_kalman(1,1) = real(P1(1,1))
        P_kalman(2,2) = real(P1(1,1))
        P_kalman(1,3) = real(P1(1,2))
        P_kalman(3,1) = real(P1(2,1))
        P_kalman(2,4) = real(P1(1,2))
        P_kalman(4,2) = real(P1(2,1))
        P_kalman(3,3) = real(P1(2,2))
        P_kalman(4,4) = real(P1(2,2))

        !-- LQR gain ---------------------------------------------------------
        K_LQR      = 0.0
        K_LQR(1,1) = k1
        K_LQR(1,3) = k2
        K_LQR(2,2) = k1
        K_LQR(2,4) = k2

    elseif( automove.eq.2 )then

        !-- State transition matrix A: constant-velocity kinematic model ------
        A_1d      = 0.0
        A_1d(1,1) = 1.0
        A_1d(2,2) = 1.0

        A_1d(1,2) = dtd

        !-- Control input matrix B ----------
        B_LQR_1d      = 0.0
        B_LQR_1d(1,1) = 0.5d0 * dtd * dtd
        B_LQR_1d(2,1) = dtd

        !-- Kalman gain and steady-state covariance --------------------------
        K_kalman_1d(1,1) = alpha
        K_kalman_1d(2,1) = beta/tobs
        P_kalman_1d = real(P1)

        !-- LQR gain ---------------------------------------------------------
        K_LQR_1d(1,1) = k1
        K_LQR_1d(1,2) = k2

    endif

    end subroutine set_lqg_dt

  end subroutine autotrans

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  ! Start of supercell tracking:  set umove,vmove to 2/3 of the 0-6 km mean
  ! (ground-relative) base-state wind (Flournoy et al. 2021), and shift the
  ! winds relative to the domain (u0,ua,u3d,ug and v) to match.  The mean is
  ! weighted by layer depth (the same as a mean over levels for constant dz).
  ! Base state winds are horizontally uniform (automove is not allowed with
  ! nest_read/ext_read), so every process gets the same value.

  subroutine start_motion_supercell(u0,ua,u3d,v0,va,v3d,ug,vg,sigmaf)
  use input
  use tlm_module, only : tlm_shift
#ifdef MPI
  use mpi
#endif
  implicit none
  real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u0,ua,u3d
  real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v0,va,v3d
  real, intent(inout), dimension(kb:ke) :: ug,vg
  real, intent(in), dimension(kb:ke+1) :: sigmaf

  real, parameter :: zdep = 6000.0
  double precision :: usum,vsum,dsum,dzl
  real :: unew,vnew
  integer :: i,j,k
#ifdef MPI
  real, dimension(2) :: uv
  integer :: ierr
#endif

  ! the column at the southwest corner of the domain (processor 0):  with a
  ! base state that varies in the horizontal (external data) every
  ! processor must start from the same motion
  usum = 0.0d0
  vsum = 0.0d0
  dsum = 0.0d0
  do k=1,nk
    dzl = max( 0.0 , min(sigmaf(k+1),zdep) - sigmaf(k) )
    usum = usum + dzl*u0_gr(1,1,k)
    vsum = vsum + dzl*v0_gr(1,1,k)
    dsum = dsum + dzl
  enddo
  unew = (2.0/3.0)*sngl(usum/dsum)
  vnew = (2.0/3.0)*sngl(vsum/dsum)
#ifdef MPI
  uv(1) = unew
  uv(2) = vnew
  call MPI_BCAST(uv,2,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  unew = uv(1)
  vnew = uv(2)
#endif

  u0 = u0_gr - unew
  v0 = v0_gr - vnew
  do k=1,nk
    do j=jb,je
    do i=ib,ie+1
      ua(i,j,k)  = ua(i,j,k)  + (umove - unew)
      u3d(i,j,k) = u3d(i,j,k) + (umove - unew)
    enddo
    enddo
    do j=jb,je+1
    do i=ib,ie
      va(i,j,k)  = va(i,j,k)  + (vmove - vnew)
      v3d(i,j,k) = v3d(i,j,k) + (vmove - vnew)
    enddo
    enddo
    ug(k) = ug(k) + (umove - unew)
    vg(k) = vg(k) + (vmove - vnew)
  enddo

  call tlm_shift(umove-unew,vmove-vnew)
  umove = unew
  vmove = vnew

  end subroutine start_motion_supercell

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  ! Copy the gathered field (the first nx*ny values of dat2 on myid=0, in
  ! (nx,ny) order, see gather) to a double-precision (nx,ny) array.

  subroutine grid_to_dp(dat2,g)
  use input, only : nx,ny
  implicit none
  real, intent(in), dimension(nx,ny) :: dat2
  double precision, intent(out), dimension(nx,ny) :: g
  integer :: i,j
  do j=1,ny
  do i=1,nx
    g(i,j) = dat2(i,j)
  enddo
  enddo
  end subroutine grid_to_dp

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  ! automove = 3 (tornado) and 4 (hurricane, UNTESTED):  position (relative
  ! to the domain) of the vortex centre.  The tor_* values below are for
  ! automove = 3;  automove = 4 uses hur_rcrit, hur_zcrit, hur_search and
  ! hur_dcoarse instead.  Based on the r21.1 lqgtor version (getcenter from
  ! azimavg.F):
  !
  !   pass 1:  minimum perturbation pressure (pi') at the lowest model level,
  !            on the vorticity (corner) points, over the whole domain
  !   pass 2:  among the corner points within tor_search of that point, the
  !            one with the largest azimuthally averaged tangential
  !            (ground-relative) wind at any radius < tor_rcrit and any level
  !            up to tor_zcrit (the first level above it is included, as in
  !            getcenter)
  !
  ! Pass 2 is a coarse-to-fine search:  points about tor_dcoarse apart (a
  ! lattice that includes the pressure minimum), then about 4 times closer
  ! around each of the best tor_nbest points so far, and so on down to every
  ! grid point.  The number of points tried stays at a few hundred for any
  ! grid spacing (getcenter tried every second point in x and y, ~1/dx**2
  ! points).  The mean tangential wind is an integral over the vortex (it
  ! varies smoothly with the position of the centre), and more than one
  ! point is refined in case it has several maxima.  It is still a search:
  ! unlike trying every point, it can miss a narrow isolated maximum.
  !
  ! Other differences from getcenter:  no printing or file output;  the
  ! levels are chosen from sigma (the same on every process, also with
  ! terrain);  the tangential wind uses (dx*v-dy*u)/r instead of
  ! asin/cos/sin (same value);  winds are only needed (and stored) within
  ! tor_search+tor_rcrit of the pressure minimum;  the ring sums of many
  ! points go to myid=0 in one reduction (instead of two reductions per
  ! point);  the pressure field is copied before its ghost points are filled.
  !
  ! The grid spacing must be much smaller than tor_rcrit:  otherwise there
  ! are few (or no) points in the rings.
  !
  ! obs_ok = 0 when no point of the coarse lattice has a positive (cyclonic)
  ! mean tangential wind;  xobs,yobs are then not set.  All processes get
  ! the result.

  subroutine tornado_obs(xh,yh,xfref,yfref,ua,va,pp3d,sigma,xobs,yobs,vtmax,rtmax,ppmin,obs_ok)
  use input
#ifdef MPI
  use bc_module, only : bcs2_2d
  use comm_module, only : comm_2d_corner
  use mpi
#endif
  implicit none
  real, intent(in), dimension(ib:ie) :: xh
  real, intent(in), dimension(jb:je) :: yh
  real, intent(in), dimension(1-ngxy:nx+ngxy+1) :: xfref
  real, intent(in), dimension(1-ngxy:ny+ngxy+1) :: yfref
  real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
  real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: pp3d
  real, intent(in), dimension(kb:ke) :: sigma
  real, intent(out) :: xobs,yobs,vtmax,rtmax,ppmin,obs_ok

  integer, parameter :: maxbuf = 2000000      ! max ring sums per reduction
  integer, parameter :: maxref = 16*49        ! max refined points per best point
                                              ! (<= 16 stages of <= 7x7 points)
  real, dimension(ib:ie,jb:je) :: p2
  real, allocatable :: ut(:,:,:), vt(:,:,:)   ! (k,i,j)
  integer, allocatable :: ic(:), jc(:)        ! points tried (whole-domain indices)
  real, allocatable :: vc(:), rc(:)           ! their max mean wind, and its radius
  real :: rddr, ppdp, xp, yp, dloc
  real :: rcrit, zcrit, search, dcoarse      ! search values (tornado or hurricane)
  integer :: i,j,k,ii,jj,n,nr,kmax,nc,ne,ncmax,ipmin,jpmin,imin,imax,jmin,jmax
  integer :: i1,i2,j1,j2,sx,sy,sxn,syn,hx,hy,ibest
  integer, dimension(tor_nbest) :: best
#ifdef MPI
  integer :: mpierr,loc
  real, dimension(2) :: valmin
#endif

  if( automove.eq.4 )then
    rcrit   = hur_rcrit
    zcrit   = hur_zcrit
    search  = hur_search
    dcoarse = hur_dcoarse
  else
    rcrit   = tor_rcrit
    zcrit   = tor_zcrit
    search  = tor_search
    dcoarse = tor_dcoarse
  endif

  xobs = 0.0
  yobs = 0.0
  vtmax = 0.0
  rtmax = 0.0
  obs_ok = 0.0

  !-----------------------------------------------------------------
  ! pass 1:  minimum pi' at the lowest level (vorticity points)

  do j=jb,je
  do i=ib,ie
    p2(i,j) = pp3d(i,j,1)
  enddo
  enddo
#ifdef MPI
  call bcs2_2d(p2)
  call comm_2d_corner(p2)
#endif

  ppmin = 1.0e30
  ipmin = 1
  jpmin = 1
  do j=1,nj+1
  do i=1,ni+1
    ppdp = 0.25*( (p2(i-1,j-1)+p2(i,j)) + (p2(i-1,j)+p2(i,j-1)) )
    if( ppdp.lt.ppmin )then
      ppmin = ppdp
      ipmin = i
      jpmin = j
    endif
  enddo
  enddo

#ifdef MPI
  valmin(1) = ppmin
  valmin(2) = myid
  call mpi_allreduce(mpi_in_place,valmin,1,MPI_2REAL,MPI_MINLOC,MPI_COMM_WORLD,mpierr)
  ppmin = valmin(1)
  loc = nint(valmin(2))
  ipmin = ipmin + (myi1-1)
  jpmin = jpmin + (myj1-1)
  call MPI_BCAST(ipmin,1,MPI_INTEGER,loc,MPI_COMM_WORLD,mpierr)
  call MPI_BCAST(jpmin,1,MPI_INTEGER,loc,MPI_COMM_WORLD,mpierr)
#endif

  xp = xfref(ipmin)
  yp = yfref(jpmin)

  !-----------------------------------------------------------------
  ! pass 2:  maximum azimuthally averaged tangential wind

  rddr = max( 1.0/min_dx , 1.0/min_dy )
  nr = int( rcrit*rddr + 1 )

  kmax = 0
  do while( sigma(kmax).le.zcrit .and. kmax.lt.nk )
    kmax = kmax+1
  enddo

  ! ground-relative winds at this process's cell centres that any of the
  ! points can use (none on most processes)
  i1 = ni+1
  i2 = 0
  do i=1,ni
    if( abs(xh(i)-xp).lt.(search+rcrit) )then
      i1 = min(i1,i)
      i2 = max(i2,i)
    endif
  enddo
  j1 = nj+1
  j2 = 0
  do j=1,nj
    if( abs(yh(j)-yp).lt.(search+rcrit) )then
      j1 = min(j1,j)
      j2 = max(j2,j)
    endif
  enddo
  allocate( ut(kmax,i1:i2,j1:j2) , vt(kmax,i1:i2,j1:j2) )
  do j=j1,j2
  do i=i1,i2
  do k=1,kmax
    ut(k,i,j) = 0.5*( ua(i,j,k) + ua(i+1,j,k) ) + umove
    vt(k,i,j) = 0.5*( va(i,j,k) + va(i,j+1,k) ) + vmove
  enddo
  enddo
  enddo

  ! range of corner points (whole-domain indices) within search
  imin = ipmin
  do while( imin.gt.1 )
    if( xp-xfref(imin-1).gt.search ) exit
    imin = imin-1
  enddo
  imax = ipmin
  do while( imax.lt.nx+1 )
    if( xfref(imax+1)-xp.gt.search ) exit
    imax = imax+1
  enddo
  jmin = jpmin
  do while( jmin.gt.1 )
    if( yp-yfref(jmin-1).gt.search ) exit
    jmin = jmin-1
  enddo
  jmax = jpmin
  do while( jmax.lt.ny+1 )
    if( yfref(jmax+1)-yp.gt.search ) exit
    jmax = jmax+1
  enddo

  ! first stage:  spacing in grid points (from the grid spacing at the
  ! pressure minimum)
  ii = min(ipmin,nx)
  dloc = xfref(ii+1)-xfref(ii)
  sx = max( 1 , nint(dcoarse/dloc) )
  jj = min(jpmin,ny)
  dloc = yfref(jj+1)-yfref(jj)
  sy = max( 1 , nint(dcoarse/dloc) )

  ncmax = ((imax-imin)/sx+1)*((jmax-jmin)/sy+1) + tor_nbest*maxref
  allocate( ic(ncmax) , jc(ncmax) , vc(ncmax) , rc(ncmax) )

  nc = 0     ! points in the list
  ne = 0     ! points evaluated
  do jj=jpmin-((jpmin-jmin)/sy)*sy,jmax,sy
  do ii=ipmin-((ipmin-imin)/sx)*sx,imax,sx
    call add_point(ii,jj)
  enddo
  enddo
  call eval_points
  call get_best

  ! refine (every process has the same list and values, so all make the
  ! same choices)
  do while( best(1).gt.0 .and. (sx.gt.1 .or. sy.gt.1) )
    sxn = max( 1 , nint(0.25*sx) )
    syn = max( 1 , nint(0.25*sy) )
    ! cover half of the old spacing on each side
    hx = (sx+2*sxn-1)/(2*sxn)
    hy = (sy+2*syn-1)/(2*syn)
    do n=1,tor_nbest
      if( best(n).gt.0 )then
        do jj=jc(best(n))-hy*syn,jc(best(n))+hy*syn,syn
        do ii=ic(best(n))-hx*sxn,ic(best(n))+hx*sxn,sxn
          call add_point(ii,jj)
        enddo
        enddo
      endif
    enddo
    call eval_points
    call get_best
    sx = sxn
    sy = syn
  enddo

  ibest = best(1)
  if( ibest.gt.0 )then
    obs_ok = 1.0
    xobs = xfref(ic(ibest))
    yobs = yfref(jc(ibest))
    vtmax = vc(ibest)
    rtmax = rc(ibest)
  endif

  deallocate( ut , vt , ic , jc , vc , rc )

  CONTAINS

    !-----------------------------------------------------------------
    ! add a point to the list, if it is in the search area and is new

    subroutine add_point(ip,jp)
    implicit none
    integer, intent(in) :: ip,jp
    integer :: m
    if( ip.lt.imin .or. ip.gt.imax .or. jp.lt.jmin .or. jp.gt.jmax ) return
    if( sqrt( (xfref(ip)-xp)**2 + (yfref(jp)-yp)**2 ).gt.search ) return
    do m=1,nc
      if( ic(m).eq.ip .and. jc(m).eq.jp ) return
    enddo
    nc = nc+1
    ic(nc) = ip
    jc(nc) = jp
    end subroutine add_point

    !-----------------------------------------------------------------
    ! the best points evaluated so far (0 = none), best first

    subroutine get_best
    implicit none
    integer :: m,n1,n2
    best = 0
    do m=1,ne
      if( vc(m).gt.0.0 )then
        do n1=1,tor_nbest
          if( best(n1).eq.0 ) exit
          if( vc(m).gt.vc(best(n1)) ) exit
        enddo
        if( n1.le.tor_nbest )then
          do n2=tor_nbest,n1+1,-1
            best(n2) = best(n2-1)
          enddo
          best(n1) = m
        endif
      endif
    enddo
    end subroutine get_best

    !-----------------------------------------------------------------
    ! maximum azimuthally averaged tangential wind (vc) and its radius (rc)
    ! for the new points in the list (ne+1 to nc)

    subroutine eval_points
    implicit none
    double precision, allocatable :: davg(:,:,:)   ! (k,ring,point)
    integer, allocatable :: navg(:,:)
    real :: ddx,ddy,rr,vm,rm
    double precision :: rn
    integer :: c,c1,c2,m,ir,nchunk,ia,iz

    if( nc.le.ne ) return

    nchunk = max( 1 , min( nc-ne , maxbuf/max(1,nr*kmax) ) )
    allocate( davg(kmax,nr,nchunk) , navg(nr,nchunk) )

    do c1=ne+1,nc,nchunk
      c2 = min( nc , c1+nchunk-1 )
      davg = 0.0d0
      navg = 0
      do c=c1,c2
        m = c-c1+1
        ! cells within rcrit in x
        ia = i1
        do while( ia.le.i2 )
          if( xh(ia)-xfref(ic(c)).gt.-rcrit ) exit
          ia = ia+1
        enddo
        iz = i2
        do while( iz.ge.ia )
          if( xh(iz)-xfref(ic(c)).lt.rcrit ) exit
          iz = iz-1
        enddo
        do j=j1,j2
          ddy = yh(j)-yfref(jc(c))
          if( abs(ddy).ge.rcrit ) cycle
          do i=ia,iz
            ddx = xh(i)-xfref(ic(c))
            rr = sqrt( ddx*ddx + ddy*ddy )
            if( rr.lt.rcrit )then
              ir = 1 + int( rr*rddr )
              navg(ir,m) = navg(ir,m) + 1
              if( rr.ge.1.0e-4 )then
                do k=1,kmax
                  davg(k,ir,m) = davg(k,ir,m) + ( ddx*vt(k,i,j) - ddy*ut(k,i,j) )/rr
                enddo
              endif
            endif
          enddo
        enddo
      enddo
#ifdef MPI
      if( myid.eq.0 )then
        call MPI_REDUCE(mpi_in_place,davg,nr*kmax*nchunk,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,mpierr)
        call MPI_REDUCE(mpi_in_place,navg,nr*nchunk     ,MPI_INTEGER         ,MPI_SUM,0,MPI_COMM_WORLD,mpierr)
      else
        call MPI_REDUCE(davg        ,davg,nr*kmax*nchunk,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,mpierr)
        call MPI_REDUCE(navg        ,navg,nr*nchunk     ,MPI_INTEGER         ,MPI_SUM,0,MPI_COMM_WORLD,mpierr)
      endif
#endif
      if( myid.eq.0 )then
        do c=c1,c2
          m = c-c1+1
          vm = 0.0
          rm = 0.0
          do k=1,kmax
          do ir=1,nr
            rn = 1.0d0/dble(max(1,navg(ir,m)))
            if( davg(k,ir,m)*rn .gt. vm )then
              vm = davg(k,ir,m)*rn
              rm = ((ir-1) + 0.5)/rddr
            endif
          enddo
          enddo
          vc(c) = vm
          rc(c) = rm
        enddo
      endif
    enddo

#ifdef MPI
    call MPI_BCAST(vc(ne+1),nc-ne,MPI_REAL,0,MPI_COMM_WORLD,mpierr)
    call MPI_BCAST(rc(ne+1),nc-ne,MPI_REAL,0,MPI_COMM_WORLD,mpierr)
#endif
    ne = nc

    deallocate( davg , navg )

    end subroutine eval_points

  end subroutine tornado_obs

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  ! Sidecar csv file (cm1out_lqg.csv in the run directory), one row per LQG
  ! update, written by myid=0.  A new file (with a header) is started on a
  ! cold start (irst=0);  a restart (irst=1) appends to the file if it
  ! exists, so after restarting from an earlier time the file holds rows
  ! from both runs for the overlapping steps (keep the last row per time).
  ! The first column, the model time mtime (s), is the index.
  !
  ! For automove=2 (1D, x only) the x,u values are in the x,u columns and
  ! the y,v columns are 0.
  !
  ! obs_ok:  1 = observation, 0 = none found (the centre of the domain was
  ! used), -1 = no observation on this step (automove=3,4, between
  ! observations:  prediction only;  obs_x,obs_y,obs_aux* and kkal_* are 0)
  !
  ! obs_aux1,obs_aux2,obs_aux3:
  !   automove=1:  UH threshold (99.75th percentile of the smoothed UH), sum
  !                of the UH weights in the search window, maximum of the
  !                unsmoothed UH in the search window (m2/s2;  no
  !                observation if < uh_obs_min)
  !   automove=2:  column index of the observation (0 = none), cold-pool
  !                threshold (K), 0
  !   automove=3,4:  maximum azimuthally averaged tangential wind (m/s), its
  !                radius (m), minimum pi' at the lowest level

  subroutine lqg_csv(nstep,mtime,dt,obs_ok,zx,zy,aux1,aux2,aux3,  &
                     xprior,xkal,pkal,kkal,klqr_pos,klqr_vel,xlqr,ulqr_x,ulqr_y)
  use input, only : irst,automove,umove,vmove
  implicit none
  integer, intent(in) :: nstep
  double precision, intent(in) :: mtime
  real, intent(in) :: dt,obs_ok,aux1,aux2,aux3
  double precision, intent(in) :: zx,zy,klqr_pos,klqr_vel,ulqr_x,ulqr_y
  double precision, intent(in), dimension(4,1) :: xprior,xkal,xlqr
  real, intent(in), dimension(4,4) :: pkal
  double precision, intent(in), dimension(4,2) :: kkal

  integer, save :: iu
  logical, save :: opened = .false.
  logical :: ex
  integer :: i,j
  character(len=1), parameter, dimension(4) :: sv = (/ 'x','y','u','v' /)
  character(len=4096) :: hdr

  if( .not. opened )then
    opened = .true.
    inquire(file='cm1out_lqg.csv',exist=ex)
    if( irst.eq.1 .and. ex )then
      open(newunit=iu,file='cm1out_lqg.csv',status='old',position='append',action='write')
    else
      open(newunit=iu,file='cm1out_lqg.csv',status='replace',action='write')
      hdr = 'time,nstep,dt,automove,obs_ok,obs_x,obs_y,obs_aux1,obs_aux2,obs_aux3'
      do i=1,4
        hdr = trim(hdr)//',xprior_'//sv(i)
      enddo
      do i=1,4
        hdr = trim(hdr)//',xkal_'//sv(i)
      enddo
      do i=1,4
      do j=1,4
        hdr = trim(hdr)//',pkal_'//sv(i)//sv(j)
      enddo
      enddo
      do i=1,4
        hdr = trim(hdr)//',kkal_'//sv(i)//'_obsx,kkal_'//sv(i)//'_obsy'
      enddo
      hdr = trim(hdr)//',klqr_pos,klqr_vel'
      do i=1,4
        hdr = trim(hdr)//',xlqr_'//sv(i)
      enddo
      hdr = trim(hdr)//',ulqr_x,ulqr_y,umove,vmove'
      write(iu,'(a)') trim(hdr)
    endif
  endif

  ! (double precision quantities with 17 significant digits)
  write(iu,'(f0.6,",",i0,",",es15.8,",",i0,",",es16.8e3,2(",",es25.16e3),3(",",es16.8e3),  &
           & 8(",",es25.16e3),16(",",es16.8e3),16(",",es25.16e3),2(",",es16.8e3))')       &
        mtime,nstep,dt,automove,obs_ok,zx,zy,aux1,aux2,aux3,                    &
        xprior(:,1),xkal(:,1),((pkal(i,j),j=1,4),i=1,4),                         &
        ((kkal(i,j),j=1,2),i=1,4),klqr_pos,klqr_vel,xlqr(:,1),ulqr_x,ulqr_y,    &
        umove,vmove
  flush(iu)

  end subroutine lqg_csv

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


  subroutine gather(var,dat1,dat2,dat3,reqt)
  use input
#ifdef MPI
  use mpi
#endif
  implicit none

  real, intent(in), dimension(ib:ie,jb:je) :: var
  real, intent(inout), dimension(ni,nj) :: dat1
  real, intent(inout), dimension(nx,ny) :: dat2
  real, intent(inout), dimension(ni,nj,0:d3n-1) :: dat3
  integer, intent(inout), dimension(d3t) :: reqt

  !----

  integer :: i,j
#ifdef MPI
  integer :: fooi,fooj,nn,nnn,n1,n2,ntot,index2
  integer :: index,tag,proc,reqs,msk,mpierr
#endif

  !-------------------------------------------------------------------
  ! This subroutine collects data (from other processors if this is a
  ! MPI run)
  !-------------------------------------------------------------------

#ifdef MPI
  msk = 0
  tag = 1111
#endif

#ifndef MPI
    !-------------------- non-MPI section --------------------!
!$omp parallel do default(shared)   &
!$omp private(i,j)
    do j=1,nj
    do i=1,ni
      dat2(i,j)=var(i,j)
    enddo
    enddo
#else
    !-------------------- MPI section --------------------!

    ! Note: cm1r21.1 renamed nodemaster -> nodeleader
    IF(myid.ne.nodeleader)THEN
      ! ordinary processor ... send data to nodeleader:
!$omp parallel do default(shared)   &
!$omp private(i,j)
      do j=1,nj
      do i=1,ni
        dat1(i,j)=var(i,j)
      enddo
      enddo
      call MPI_ISEND(dat1(1,1),ni*nj,MPI_REAL,nodeleader,tag,MPI_COMM_WORLD,reqs,mpierr)
      call MPI_WAIT(reqs,MPI_STATUS_IGNORE,mpierr)
      ! DONE, ordinary processors
    ELSE
      ! begin nodeleader section:
        ! start receives from all other processors on a node:
        do proc=myid+1,myid+(ppnode-1)
          call MPI_IRECV(dat3(1,1,proc),ni*nj,MPI_REAL,proc,tag,MPI_COMM_WORLD,reqt(proc-myid),mpierr)
        enddo
      IF(myid.ne.msk)THEN
        ! nodeleader, not proc msk:
!$omp parallel do default(shared)  &
!$omp private(i,j)
        do j=1,nj
        do i=1,ni
          dat3(i,j,myid)=var(i,j)
        enddo
        enddo
        ! wait for receives to finish:
        call mpi_waitall(ppnode-1,reqt(1:ppnode-1),MPI_STATUSES_IGNORE,mpierr)
        ! send data to processor msk:
        call MPI_ISEND(dat3(1,1,myid),ni*nj*ppnode,MPI_REAL,msk,tag+1,MPI_COMM_WORLD,reqs,mpierr)
        ! wait for send to finish:
        call MPI_WAIT(reqs,MPI_STATUS_IGNORE,mpierr)
        ! DONE, nodeleader (not proc msk)
      ELSE
        ! proc msk:
          ! start receives from other nodeleaders:
          do nn = 1,(nodes-1)
            if( nn.le.mynode )then
              proc = (nn-1)*ppnode
            else
              proc = nn*ppnode
            endif
            call MPI_IRECV(dat3(1,1,proc),ni*nj*ppnode,MPI_REAL,proc,tag+1,MPI_COMM_WORLD,reqt(ppnode-1+nn),mpierr)
          enddo
        ! my data:
        if( myid.eq.0 )then
!$omp parallel do default(shared)  &
!$omp private(i,j)
          do j=1,nj
          do i=1,ni
            dat2(i,j)=var(i,j)
          enddo
          enddo
        else
          fooj = myid / nodex + 1
          fooi = myid - (fooj-1)*nodex  + 1
          fooi = (fooi-1)*ni
          fooj = (fooj-1)*nj
!$omp parallel do default(shared)  &
!$omp private(i,j)
          do j=1,nj
          do i=1,ni
            dat2(fooi+i,fooj+j)=var(i,j)
          enddo
          enddo
        endif
        ! wait for data to arrive:
        ntot = ppnode-1 + nodes-1
        do nn=1,ntot
          call mpi_waitany(ntot,reqt(1:ntot),index,MPI_STATUS_IGNORE,mpierr)
          if( index.le.(ppnode-1) )then
            ! data from ordinary procs on node:
            proc = myid+index
            fooj = proc / nodex + 1
            fooi = proc - (fooj-1)*nodex  + 1
            fooi = (fooi-1)*ni
            fooj = (fooj-1)*nj
!$omp parallel do default(shared)  &
!$omp private(i,j)
            do j=1,nj
            do i=1,ni
              dat2(fooi+i,fooj+j) = dat3(i,j,proc)
            enddo
            enddo
          else
            ! data from other nodeleaders:
            index2 = index-(ppnode-1)
            if( index2.le.mynode )then
              index2 = index2-1
            endif
            n1 = index2*ppnode
            n2 = (index2+1)*ppnode-1
            do nnn = n1,n2
              proc = nnn
              fooj = proc / nodex + 1
              fooi = proc - (fooj-1)*nodex  + 1
              fooi = (fooi-1)*ni
              fooj = (fooj-1)*nj
!$omp parallel do default(shared)  &
!$omp private(i,j)
              do j=1,nj
              do i=1,ni
                dat2(fooi+i,fooj+j) = dat3(i,j,proc)
              enddo
              enddo
            enddo
          endif
        enddo
        ! DONE, proc 0
      ENDIF
      !-------------------- end MPI section --------------------!
    ENDIF
    ! seems to help with memory:
    call MPI_BARRIER (MPI_COMM_WORLD,mpierr)
#endif


    end subroutine gather


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

! This is a copy of code found in gaussian_filter.py. These two implementations
! must remain equivalent for tests to pass.
subroutine gaussian_krnl(sigma_gauss, krnl, truncate)

    use misclibs
    use input
    use constants

    real, intent(in) :: sigma_gauss
    double precision, intent(inout), dimension(nx,ny):: krnl
    real, intent(in), optional :: truncate

    integer :: radius, trunc, i, j, di, dj

    if (present(truncate)) then
        trunc = truncate
    else
        trunc = 4.0
    endif

    radius = int(trunc * sigma_gauss + 0.5)

    ! centred on index (1,1) and wrapped periodically (distance from index 1
    ! is min(i-1,nx-i+1)), so the FFT convolution does not shift the field
    do i = 1,nx
      di = min(i-1, nx-i+1)
      do j = 1,ny
        dj = min(j-1, ny-j+1)
        if ((di<=radius).AND.(dj<=radius)) then
          krnl(i,j)=exp(-0.5 * (di**2 + dj**2) / sigma_gauss**2)
        else
          krnl(i,j) = 0.0
        endif
      enddo
    enddo

    krnl = krnl / sum(krnl)

end subroutine gaussian_krnl

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

! This is a copy of code found at https://www.mjr19.org.uk/IT/sorts/sorts.f90

recursive subroutine quicksort(array)
  integer, parameter :: prec=kind(1d0), i64=selected_int_kind(15)
  real(prec), intent(inout)::array(:)
  real(prec) :: temp,pivot
  integer :: i,j,last,left,right

  last=size(array)

  if (last.lt.50) then ! use insertion sort on small arrays
     do i=2,last
        temp=array(i)
        do j=i-1,1,-1
           if (array(j).le.temp) exit
           array(j+1)=array(j)
        enddo
        array(j+1)=temp
     enddo
     return
  endif
  ! find median of three pivot
  ! and place sentinels at first and last elements
  temp=array(last/2)
  array(last/2)=array(2)
  if (temp.gt.array(last)) then
     array(2)=array(last)
     array(last)=temp
  else
     array(2)=temp
  endif
  if (array(1).gt.array(last)) then
     temp=array(1)
     array(1)=array(last)
     array(last)=temp
  endif
  if (array(1).gt.array(2)) then
     temp=array(1)
     array(1)=array(2)
     array(2)=temp
  endif
  pivot=array(2)

  left=3
  right=last-1
  do
     do while(array(left).lt.pivot)
        left=left+1
     enddo
     do while(array(right).gt.pivot)
        right=right-1
     enddo
     if (left.ge.right) exit
     temp=array(left)
     array(left)=array(right)
     array(right)=temp
     left=left+1
     right=right-1
  enddo
  if (left.eq.right) left=left+1
  call quicksort(array(1:left-1))
  call quicksort(array(left:))

end subroutine quicksort

  !-------------------------------------------------------------------------
  ! Closed-form steady-state LQG for one axis of the double integrator
  !   x(k+1) = [1 T; 0 1] x(k) + [T**2/2; T] a(k)
  ! (Kalata 1984 for the filter;  the discrete return-difference identity,
  ! Kalman 1964, Kwakernaak and Sivan 1972 sec. 6.4.8, for the LQR).  The
  ! forms avoid cancellation (computed in double precision here).
  !-------------------------------------------------------------------------

  subroutine kalman_gains_cf(sigv,R,T,alpha,beta,P)
    ! Steady-state alpha-beta (Kalman) gains and posterior covariance for
    ! the discrete white-noise-acceleration model (acceleration variance
    ! sigv, piecewise constant over T) and a position observation of
    ! variance R every T:  K = [alpha, beta/T].
    implicit none
    double precision, intent(in)  :: sigv,R,T
    double precision, intent(out) :: alpha,beta
    double precision, intent(out), dimension(2,2) :: P
    double precision :: lam,xi
    lam   = T*T*sqrt(sigv/R)                         ! tracking index
    xi    = 2.0d0*lam/(lam + sqrt(lam*lam + 8.0d0*lam))  ! = 1 - sqrt(1 - alpha)
    alpha = xi*(2.0d0 - xi)
    beta  = 2.0d0*xi*xi
    P(1,1) = alpha*R
    P(1,2) = beta/T*R
    P(2,1) = P(1,2)
    P(2,2) = beta*(2.0d0*alpha - beta)/(2.0d0*(1.0d0 - xi)**2*T*T)*R
  end subroutine kalman_gains_cf

  subroutine lqr_gain_cf(qx,qv,R,dt,g1,g2)
    ! Exact steady-state discrete LQR gain:  the control a = -(g1*e + g2*edot)
    ! minimizes sum( qx*e**2 + qv*edot**2 + R*a**2 ).  The closed-loop
    ! poles have the product mu**2.
    implicit none
    double precision, intent(in)  :: qx,qv,R,dt
    double precision, intent(out) :: g1,g2
    double precision :: c,bm2,root,mu,one_minus_mu
    c    = sqrt(4.0d0 + qv*dt*dt/R)
    bm2  = qv*dt*dt/R/(c + 2.0d0) + 0.5d0*dt*dt*sqrt(qx/R)   ! gamma - 2
    root = sqrt(bm2*(bm2 + 4.0d0))                          ! sqrt(gamma**2 - 4)
    mu   = 2.0d0/(2.0d0 + bm2 + root)
    one_minus_mu = (bm2 + root)/(2.0d0 + bm2 + root)
    g1   = mu*sqrt(qx/R)
    g2   = one_minus_mu*(1.0d0 + mu)/dt + 0.5d0*g1*dt
  end subroutine lqr_gain_cf

END MODULE autotrans_module
