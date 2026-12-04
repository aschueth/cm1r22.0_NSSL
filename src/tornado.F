!-----------------------------------------------------------------------
!
!  tornado_module:  options for idealized tornado-vortex ("Fiedler
!  chamber") simulations, namelist group &torsim_params.
!
!  Ported from the cm1r21.1.tor / cm1r21.1.lqgtor trees (D. Candela,
!  Y. Pan, A. Schueth).  Everything here is off by default.
!
!    tor_sim = 1      elliptical updraft forcing added to the w tendency
!    rndm_bndry_prt   random theta perturbations of size bndry_prt_mag
!                     on open lateral boundaries
!    znt_het = 1      roughness z01 for x < znt_xhet, z02 beyond
!    initsfc = 5      land-use luin inside the box xl..xr, ybot..ytop,
!                     luout outside (&param12)
!
!  The random numbers are a hash of the global grid indices, the model
!  time and the call site, so they are the same for any processor count
!  and after a restart.
!
!-----------------------------------------------------------------------

  module tornado_module

  implicit none

  private
  public :: tor_sim,rndm_bndry_prt,znt_het,luin,luout,                    &
            zctor,bhradtor,bvradtor,force,                                &
            bndry_prt_mag,xl,xr,ybot,ytop,z01,z02,znt_xhet,               &
            tor_params_read,tor_params_print,tor_wforce,tor_bct,          &
            tor_znt,tor_landuse,tor_rand,                                 &
            recycle_circ,recycle_tscale_fac,recycle_spinup,               &
            recycle_prt_mag,recycle_wmean,azav_sample_dt,azav_window,     &
            randcirc,randcirc_mag

  integer :: tor_sim        = 0
  integer :: rndm_bndry_prt = 0
  integer :: znt_het        = 0
  integer :: luin           = 18
  integer :: luout          = 3

  real :: zctor         = 8000.0    ! height of the center of the forcing (m)
  real :: bhradtor      = 3000.0    ! horizontal radius of the forcing (m)
  real :: bvradtor      = 7000.0    ! vertical radius of the forcing (m)
  real :: force         = 0.359     ! maximum forcing (m/s^2)
  real :: bndry_prt_mag = 0.25      ! boundary theta perturbations (K)
  real :: xl            = 3000.0    ! land-use box (initsfc = 5) (m)
  real :: xr            = 4000.0
  real :: ybot          = 0.0
  real :: ytop          = 1000.0
  real :: z01           = 0.01      ! roughness for x < znt_xhet (m)
  real :: z02           = 0.1       ! roughness for x >= znt_xhet (m)
  real :: znt_xhet      = 2500.0    ! x of the roughness change (m)

  ! circular eddy recycling and random ring perturbations (tor_recycle.F;
  ! the ring geometry is in &param18)
  integer :: recycle_circ       = 0
  integer :: recycle_wmean      = 0       ! 0 = w mean set to zero, 1 = azimuthal mean
  integer :: randcirc           = 0
  real :: recycle_tscale_fac    = 10.0    ! relaxation time (in time steps)
  real :: recycle_spinup        = 1800.0  ! random noise instead of recycling before this time (s)
  real :: recycle_prt_mag       = 0.25    ! size of that noise (m/s, K)
  real :: azav_sample_dt        = 1.0     ! time between samples of the azimuthal mean (s)
  real :: azav_window           = 300.0   ! averaging window (s)
  real :: randcirc_mag          = 0.25    ! randcirc noise (m/s, K)

  ! accepted for compatibility with r21 namelists (debris trajectories
  ! were never implemented there):
  integer :: idebris    = 0
  integer :: debris_num = 0

  namelist /torsim_params/                                                &
          tor_sim,rndm_bndry_prt,bndry_prt_mag,                           &
          zctor,bhradtor,bvradtor,force,                                  &
          znt_het,xl,xr,ybot,ytop,z01,z02,znt_xhet,luin,luout,            &
          idebris,debris_num,recycle_circ,recycle_tscale_fac,             &
          recycle_spinup,recycle_prt_mag,recycle_wmean,azav_sample_dt,    &
          azav_window,randcirc,randcirc_mag

  CONTAINS

!-----------------------------------------------------------------------

    subroutine tor_params_read
    use input, only : myid
#ifdef MPI
    use mpi
#endif
    implicit none
    integer :: ios,ierr

    if( myid.eq.0 )then
      open(unit=20,file='namelist.input',form='formatted',status='old',     &
           access='sequential',err=8050)
      read(20,nml=torsim_params,iostat=ios)
      ! a missing group (end of file) leaves the defaults:
      if( ios.gt.0 )then
        print *
        print *,'  8052: error reading torsim_params section of namelist.input '
        print *
        print *,'    ... stopping cm1 ... '
        print *
        call stopcm1
      endif
      close(unit=20)
    endif

#ifdef MPI
    call MPI_BCAST(tor_sim       ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(rndm_bndry_prt,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(znt_het       ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(luin          ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(luout         ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(idebris       ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(debris_num    ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(zctor         ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(bhradtor      ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(bvradtor      ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(force         ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(bndry_prt_mag ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(xl            ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(xr            ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ybot          ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ytop          ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(z01           ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(z02           ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(znt_xhet      ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(recycle_circ  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(recycle_wmean ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(randcirc      ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(recycle_tscale_fac,1,MPI_REAL,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(recycle_spinup,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(recycle_prt_mag,1,MPI_REAL  ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(azav_sample_dt,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(azav_window   ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(randcirc_mag  ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
#endif

    return

8050 continue
    print *
    print *,'  8050: error opening namelist.input (torsim_params) '
    print *
    call stopcm1

    end subroutine tor_params_read

!-----------------------------------------------------------------------

    subroutine tor_params_print(dowr,outfile)
    use input, only : initsfc
    implicit none
    logical, intent(in) :: dowr
    integer, intent(in) :: outfile

    if( .not. dowr ) return
    write(outfile,*)
    write(outfile,*) '  torsim_params:'
    write(outfile,*) 'tor_sim        = ',tor_sim
    write(outfile,*) 'rndm_bndry_prt = ',rndm_bndry_prt
    write(outfile,*) 'znt_het        = ',znt_het
    if( tor_sim.eq.1 )then
      write(outfile,*) 'zctor          = ',zctor
      write(outfile,*) 'bhradtor       = ',bhradtor
      write(outfile,*) 'bvradtor       = ',bvradtor
      write(outfile,*) 'force          = ',force
    endif
    if( rndm_bndry_prt.eq.1 )then
      write(outfile,*) 'bndry_prt_mag  = ',bndry_prt_mag
    endif
    if( znt_het.eq.1 )then
      write(outfile,*) 'z01,z02        = ',z01,z02
      write(outfile,*) 'znt_xhet       = ',znt_xhet
    endif
    write(outfile,*) 'recycle_circ   = ',recycle_circ
    write(outfile,*) 'randcirc       = ',randcirc
    if( recycle_circ.eq.1 )then
      write(outfile,*) 'recycle_tscale_fac = ',recycle_tscale_fac
      write(outfile,*) 'recycle_spinup     = ',recycle_spinup
      write(outfile,*) 'recycle_prt_mag    = ',recycle_prt_mag
      write(outfile,*) 'recycle_wmean      = ',recycle_wmean
      write(outfile,*) 'azav_sample_dt     = ',azav_sample_dt
      write(outfile,*) 'azav_window        = ',azav_window
    endif
    if( randcirc.ne.0 ) write(outfile,*) 'randcirc_mag   = ',randcirc_mag
    if( initsfc.eq.5 )then
      write(outfile,*) 'xl,xr          = ',xl,xr
      write(outfile,*) 'ybot,ytop      = ',ybot,ytop
      write(outfile,*) 'luin,luout     = ',luin,luout
    endif
    write(outfile,*)

    end subroutine tor_params_print


!-----------------------------------------------------------------------
!  elliptical updraft forcing (added to wten1, after Rayleigh damping)

    subroutine tor_wforce(mtime,xh,yh,zf,wten1)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,centerx,centery
    use constants, only : pi
    implicit none
    double precision, intent(in) :: mtime
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wten1

    integer :: i,j,k
    real :: xc,yc,beta

    xc = centerx
    yc = centery

    ! evaluated at the w levels zf (r21 used the scalar heights zh);
    ! k = 1 and nk+1 are the lower and upper boundaries
    !$omp parallel do default(shared)  &
    !$omp private(i,j,k,beta)
    do k=2,nk
    do j=1,nj
    do i=1,ni
      beta = sqrt( ((xh(i)-xc)/bhradtor)**2       &
                  +((yh(j)-yc)/bhradtor)**2       &
                  +((zf(i,j,k)-zctor)/bvradtor)**2 )
      if( beta.lt.1.0 ) wten1(i,j,k) = wten1(i,j,k) + force*cos(0.5*pi*beta)
    enddo
    enddo
    enddo

    end subroutine tor_wforce


!-----------------------------------------------------------------------
!  random theta perturbations on open lateral boundaries (after bcs);
!  site distinguishes the calls within one time step

    subroutine tor_bct(mtime,site,s)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,ngxy,wbc,ebc,sbc,nbc,   &
                      ibw,ibe,ibs,ibn,myi1,myj1
    implicit none
    double precision, intent(in) :: mtime
    integer, intent(in) :: site
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: s

    integer :: i,j,k
    real :: amp

    amp = bndry_prt_mag

    if( ibw.eq.1 .and. wbc.eq.2 )then
      !$omp parallel do default(shared)  &
      !$omp private(i,j,k)
      do k=1,nk
      do j=0,nj+1
      do i=1-ngxy,1
        s(i,j,k) = amp*(2.0*tor_rand(myi1-1+i,myj1-1+j,k,mtime,site)-1.0)
      enddo
      enddo
      enddo
    endif
    if( ibe.eq.1 .and. ebc.eq.2 )then
      !$omp parallel do default(shared)  &
      !$omp private(i,j,k)
      do k=1,nk
      do j=0,nj+1
      do i=ni,ni+ngxy
        s(i,j,k) = amp*(2.0*tor_rand(myi1-1+i,myj1-1+j,k,mtime,site)-1.0)
      enddo
      enddo
      enddo
    endif
    if( ibs.eq.1 .and. sbc.eq.2 )then
      !$omp parallel do default(shared)  &
      !$omp private(i,j,k)
      do k=1,nk
      do j=1-ngxy,1
      do i=0,ni+1
        s(i,j,k) = amp*(2.0*tor_rand(myi1-1+i,myj1-1+j,k,mtime,site)-1.0)
      enddo
      enddo
      enddo
    endif
    if( ibn.eq.1 .and. nbc.eq.2 )then
      !$omp parallel do default(shared)  &
      !$omp private(i,j,k)
      do k=1,nk
      do j=nj,nj+ngxy
      do i=0,ni+1
        s(i,j,k) = amp*(2.0*tor_rand(myi1-1+i,myj1-1+j,k,mtime,site)-1.0)
      enddo
      enddo
      enddo
    endif

    end subroutine tor_bct

!-----------------------------------------------------------------------

    subroutine tor_znt(xh,znt)
    use input, only : ib,ie,jb,je
    implicit none
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(inout), dimension(ib:ie,jb:je) :: znt
    integer :: i,j

    do j=jb,je
    do i=ib,ie
      if( xh(i).lt.znt_xhet )then
        znt(i,j) = max(1.0e-12,z01)
      else
        znt(i,j) = max(1.0e-12,z02)
      endif
    enddo
    enddo

    end subroutine tor_znt

!-----------------------------------------------------------------------

    subroutine tor_landuse(xh,yh,xland,lu_index)
    use input, only : ib,ie,jb,je,ibl,iel,jbl,jel
    implicit none
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(jb:je) :: yh
    real, intent(inout), dimension(ibl:iel,jbl:jel) :: xland
    integer, intent(inout), dimension(ibl:iel,jbl:jel) :: lu_index
    integer :: i,j

    do j=jbl,jel
    do i=ibl,iel
      xland(i,j) = 1.0
      if( xh(i).ge.xl .and. xh(i).le.xr .and. yh(j).ge.ybot .and. yh(j).le.ytop )then
        lu_index(i,j) = luin
      else
        lu_index(i,j) = luout
      endif
    enddo
    enddo

    end subroutine tor_landuse

!-----------------------------------------------------------------------
!  uniform random number in [0,1) from the global indices, the model
!  time (to 1 ms) and the call site:  32-bit integer hash, no state

    real function tor_rand(ig,jg,k,mtime,site)
    implicit none
    integer, intent(in) :: ig,jg,k,site
    double precision, intent(in) :: mtime
    integer(kind=8), parameter :: m32 = 4294967295_8
    integer(kind=8) :: h,kt

    kt = nint( mtime*1.0d3 , 8 )
    h = 2166136261_8
    h = mix( ieor(h, iand(int(ig,8),m32)) )
    h = mix( ieor(h, iand(int(jg,8),m32)) )
    h = mix( ieor(h, iand(int(k ,8),m32)) )
    h = mix( ieor(h, iand(kt,m32)) )
    h = mix( ieor(h, iand(ishft(kt,-32),m32)) )
    h = mix( ieor(h, iand(int(site,8),m32)) )
    ! 24 bits, so the result is exactly representable and < 1:
    tor_rand = real( ishft(h,-8) ) / 16777216.0

    CONTAINS

      integer(kind=8) function mix(x)
      integer(kind=8), intent(in) :: x
      integer(kind=8) :: y
      ! (x xor x>>16) * 0x45d9f3b, twice, then x xor x>>16  (mod 2^32;
      !  the products stay below 2^59)
      y = iand( ieor(x,ishft(x,-16))*73244475_8 , m32 )
      y = iand( ieor(y,ishft(y,-16))*73244475_8 , m32 )
      mix = ieor(y,ishft(y,-16))
      end function mix

    end function tor_rand

!-----------------------------------------------------------------------
!  REMOVED:  tor_move (r21's translating forcing), kept here commented
!  out in case it is wanted again.  To restore it:
!    - uncomment the two routines below and add tor_bcu to the public list
!    - add  integer :: tor_move = 0  and  real :: tor_t0 = 9000.0,
!      vel_t = 10.0, vt_ramptime = 300.0  to the declarations, the
!      namelist group, the MPI_BCASTs and tor_params_print
!    - tor_wforce:  call tor_motion(mtime,vmove,disp);  xc = centerx+disp
!    - solve2.F, right after  call bcu(u3d):
!        if( tor_move.eq.1 ) call tor_bcu(mtime,u3d)
!    - the eddy recycler (tor_recycle.F) would still sit at the domain
!      center
!
!  translation of the vortex:  speed and displacement at model time t
!  (velocity ramps linearly from 0 at tor_t0 to vel_t at tor_t0+vt_ramptime;
!   the displacement is v*(t-tor_t0), as in the r21 code)

!    subroutine tor_motion(mtime,vmove,disp)
!    implicit none
!    double precision, intent(in) :: mtime
!    real, intent(out) :: vmove,disp
!    real :: t0

!    vmove = 0.0
!    disp  = 0.0
!    IF( tor_move.eq.1 )THEN
!      t0 = max( 0.0 , sngl(mtime) - tor_t0 )
!      if( t0.le.vt_ramptime )then
!        vmove = t0*( vel_t/vt_ramptime )
!      else
!        vmove = vel_t
!      endif
!      disp = vmove*t0
!    ENDIF

!    end subroutine tor_motion

!-----------------------------------------------------------------------
!  u on open west/east boundaries = translation speed (after bcu):  as in
!  r21 this includes u(1) and u(ni).  Unlike r21 it sets every halo
!  point of the strips, including the south/north halo rows, which bcu
!  had filled from the values before this override (r21 left those, and
!  u(ni+1+ngxy), at their bcu values, so a restart, whose halos come from
!  the overridden values, did not reproduce the run)

!    subroutine tor_bcu(mtime,u)
!    use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,ngxy,wbc,ebc,ibw,ibe
!    implicit none
!    double precision, intent(in) :: mtime
!    real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u

!    integer :: i,j,k
!    real :: vmove,disp

!    call tor_motion(mtime,vmove,disp)

!    if( ibw.eq.1 .and. wbc.eq.2 )then
!     !!$omp parallel do default(shared)  &
!     !!$omp private(i,j,k)
!      do k=1,nk
!      do j=jb,je
!      do i=1-ngxy,1
!        u(i,j,k) = vmove
!      enddo
!      enddo
!      enddo
!    endif
!    if( ibe.eq.1 .and. ebc.eq.2 )then
!     !!$omp parallel do default(shared)  &
!     !!$omp private(i,j,k)
!      do k=1,nk
!      do j=jb,je
!      do i=ni,ni+1+ngxy
!        u(i,j,k) = vmove
!      enddo
!      enddo
!      enddo
!    endif

!    end subroutine tor_bcu

!-----------------------------------------------------------------------

  end module tornado_module
