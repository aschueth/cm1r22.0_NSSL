!-----------------------------------------------------------------------
!
!  tlm_module:  thin-boundary-layer model ("TLM", Cabot 2000) under the
!  lowest model level, namelist group &tlm_params.  Off by default.
!
!  Ported from cm1r21.1.lqgtortble (tlmcode.F), which came from A. Wang's
!  r19.10 "ctlm" code (2019-2020).
!
!  The TLM is a fine vertical grid of nktlm levels in every column,
!  between the ground and the scalar level kcm1tlm of the model:
!     dztlm     = zh(kcm1tlm)/(nktlm-0.5)
!     u,v at      z = (k-0.5)*dztlm   (k = 1..nktlm;  level nktlm is
!                                      at zh(kcm1tlm))
!     w,nu at     z = (k-1)*dztlm     (k = 1 is the ground)
!  It carries its own horizontal wind (utlm, vtlm), with
!     - advection (5th-order fluxes) by utlm, vtlm and wtlm (wtlm from
!       continuity, zero at the ground)
!     - implicit vertical diffusion with eddy viscosity nut_tlm:
!         tlm_nu = 1:  mixing length, (kappa*(z+z0))**2 * |dV/dz|
!         tlm_nu = 2:  ust*kappa*(z+z0)  (Cabot 2000)
!     - the model's pressure-gradient acceleration at the lowest level
!       (captured around the acoustic step, solve2.F), Coriolis, and
!       the large-scale pressure gradient (lspgrad) at the lowest level
!     - at the top (level nktlm) the model wind at level kcm1tlm
!     - at the ground:  tlm_bbc = 2  no slip;  tlm_bbc = 3  semi-slip,
!       with ust from the neutral log law (getcecd) applied to the TLM
!       wind at level tlm_kref (default nint(nktlm/4))
!  The TLM surface stress then replaces the model's surface stress
!  (t13,t23 at k=1, in sfc_and_turb right after gettau).
!
!  Differences from r21 (all are bugs or gaps in the r19/r21 code):
!    - the pressure-gradient forcing was never captured in r21 (zero)
!    - with niter > 1 advection sub-steps (always, as niter >= 2), every
!      sub-step restarted from the start-of-step state, so the TLM
!      advanced by dt/niter per model step;  the sub-steps now chain
!    - the vertical Courant number used max(w), not max(|w|)
!    - Coriolis with imove:  fcor*0.25*(v+..+v + vmove), not
!      fcor*(0.25*(v+..+v) + vmove);  and the v tendency used u values
!      already updated in the same stage
!    - the large-scale pressure gradient:  lspgrad = 1 only (from a copy
!      of the initial u0,v0); now every lspgrad option, current values
!    - wtlm from continuity ignored grid stretching (rdx, not rdx*uh)
!    - the TLM overwrote the model's ust, u1, v1, s1, u10, v10, s10, cd,
!      ch, cq and znt; these went into restart files, so the pass after
!      a restart (getsfc = .false.) used different values than the run
!      did, and restarts did not reproduce the run.  The TLM now uses
!      its own copies and changes only the surface stress (and stau).
!    - the TLM stress was applied after gettau in cm1.F, after the
!      immersed-boundary, obstacle-drag and NBA (sgsmodel 5,6) uses of
!      the surface stress;  now right after gettau
!    - stresses are computed from the state after the TLM step, so the
!      stress depends only on saved state and restarts are exact
!    - halo rows of the tendency arrays were read uninitialized
!    - an MPI_ALLREDUCE of an unused CFL and a print every step
!    - ~900 lines of r19 boundary/MPI routines replaced by one exchange
!    - large automatic arrays on the stack every step
!
!-----------------------------------------------------------------------

  module tlm_module

  implicit none

  private
  public :: dotlm,nktlm,kcm1tlm,tlm_bbc,tlm_nu,tlm_kref,tlm_output,     &
            dztlm,tlm_loaded,                                           &
            utlm,vtlm,wtlm,nut_tlm,ust_tlm,upg,vpg,                     &
            tlm_params_read,tlm_params_print,tlm_init,tlm_start,        &
            tlm_prepare,tlm_step,tlm_stress,tlm_pg_save,tlm_pg_diff,    &
            tlm_shift

  logical :: dotlm      = .false.
  integer :: nktlm      = 20      ! number of TLM levels
  integer :: kcm1tlm    = 1       ! model level of the TLM top
  integer :: tlm_bbc    = 3       ! 2 = no slip, 3 = semi-slip
  integer :: tlm_nu     = 2       ! 1 = mixing length, 2 = Cabot (2000)
  integer :: tlm_kref   = 0       ! reference level of the log law (0 = nint(nktlm/4))
  integer :: tlm_output = 1       ! 1 = write utlm,vtlm,wtlm,nuttlm,usttlm,upgtlm,vpgtlm

  namelist /tlm_params/ dotlm,nktlm,kcm1tlm,tlm_bbc,tlm_nu,tlm_kref,     &
                        tlm_output

  real :: dztlm = 0.0, rdztlm = 0.0
  logical :: tlm_loaded = .false.     ! state read from a restart file
  logical :: dosolve_tlm = .false.
  logical :: have_diag = .false.

  ! state (u,v,w levels as described above) and diagnostics:
  real, allocatable, dimension(:,:,:) :: utlm,vtlm,wtlm,nut_tlm,t13tlm,t23tlm
  ! forcing at the lowest model level (u and v points):
  real, allocatable, dimension(:,:) :: upg,vpg,lsu,lsv
  ! private copies of the surface-layer variables (log law at tlm_kref):
  real, allocatable, dimension(:,:) :: ust_tlm,u1t,v1t,s1t,zntt,zat,cdt,cht,cqt
  real, allocatable, dimension(:,:) :: u10t,v10t,s10t
  ! work:
  real, allocatable, dimension(:,:,:) :: difu,difv,u0s,v0s,tu,tv,fz
  real, allocatable, dimension(:,:) :: fx,fy,s13,s23
  ! grid metrics (copies):
  real, allocatable, dimension(:) :: uhc,ufc,vhc,vfc

  CONTAINS

!-----------------------------------------------------------------------

    subroutine tlm_params_read
    use input, only : myid,nk,bbc,axisymm,terrain_flag,use_avg_sfc,     &
                      wbc,ebc,sbc,nbc,idoles,ipbl,horizturb,cm1setup
#ifdef MPI
    use mpi
#endif
    implicit none
    integer :: ios,ierr
    logical :: ok

    if( myid.eq.0 )then
      open(unit=20,file='namelist.input',form='formatted',status='old',     &
           access='sequential',err=8070)
      read(20,nml=tlm_params,iostat=ios)
      ! a missing group (end of file) leaves the defaults:
      if( ios.gt.0 )then
        print *
        print *,'  8071: error reading tlm_params section of namelist.input '
        print *
        call stopcm1
      endif
      close(unit=20)
    endif

#ifdef MPI
    call MPI_BCAST(dotlm     ,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(nktlm     ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(kcm1tlm   ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(tlm_bbc   ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(tlm_nu    ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(tlm_kref  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(tlm_output,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
#endif

    IF( dotlm )THEN
      if( tlm_kref.le.0 ) tlm_kref = max(1,nint(float(nktlm)/4.0))
      ok = .true.
      if( nktlm.lt.5 .or. nktlm.gt.nk ) call bad('nktlm must be 5..nk')
      if( kcm1tlm.lt.1 .or. kcm1tlm.gt.nk ) call bad('kcm1tlm must be 1..nk')
      if( tlm_bbc.ne.2 .and. tlm_bbc.ne.3 ) call bad('tlm_bbc must be 2 or 3')
      if( tlm_nu.ne.1 .and. tlm_nu.ne.2 ) call bad('tlm_nu must be 1 or 2')
      if( tlm_kref.ge.nktlm ) call bad('tlm_kref must be < nktlm')
      if( bbc.ne.3 ) call bad('dotlm requires bbc = 3 (the TLM sets the surface stress)')
      if( axisymm.ne.0 ) call bad('dotlm does not work with axisymm = 1')
      if( terrain_flag ) call bad('dotlm does not work with terrain')
      if( use_avg_sfc ) call bad('dotlm does not work with use_avg_sfc')
      if( wbc.ge.3 .or. ebc.ge.3 .or. sbc.ge.3 .or. nbc.ge.3 )          &
        call bad('dotlm requires periodic or open lateral boundaries')
      if( .not.( idoles .or. ipbl.eq.2 .or. horizturb.eq.1 .or. cm1setup.eq.3 ) )  &
        call bad('dotlm needs the stress calculation (cm1setup=1,3,4, or ipbl=2, or horizturb=1)')
      if( .not. ok ) call stopcm1
    ENDIF

    return

8070 continue
    print *
    print *,'  8070: error opening namelist.input (tlm_params) '
    print *
    call stopcm1

    CONTAINS
      subroutine bad(msg)
      character(len=*), intent(in) :: msg
      if( myid.eq.0 ) print *,'  8072: tlm_params:  ',msg
      ok = .false.
      end subroutine bad

    end subroutine tlm_params_read

!-----------------------------------------------------------------------

    subroutine tlm_params_print(dowr,outfile)
    implicit none
    logical, intent(in) :: dowr
    integer, intent(in) :: outfile

    if( .not. dowr ) return
    write(outfile,*)
    write(outfile,*) '  tlm_params:'
    write(outfile,*) 'dotlm          = ',dotlm
    if( dotlm )then
      write(outfile,*) 'nktlm          = ',nktlm
      write(outfile,*) 'kcm1tlm        = ',kcm1tlm
      write(outfile,*) 'tlm_bbc        = ',tlm_bbc
      write(outfile,*) 'tlm_nu         = ',tlm_nu
      write(outfile,*) 'tlm_kref       = ',tlm_kref
      write(outfile,*) 'tlm_output     = ',tlm_output
    endif
    write(outfile,*)

    end subroutine tlm_params_print

!-----------------------------------------------------------------------
!  allocate and set the grid (before init3d / restart_read)

    subroutine tlm_init(zh,uh,uf,vh,vf,dowr,outfile)
    use input, only : ib,ie,jb,je,kb,ke,ibl,iel,jbl,jel,myid
    implicit none
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
    real, intent(in), dimension(ib:ie) :: uh
    real, intent(in), dimension(ib:ie+1) :: uf
    real, intent(in), dimension(jb:je) :: vh
    real, intent(in), dimension(jb:je+1) :: vf
    logical, intent(in) :: dowr
    integer, intent(in) :: outfile
    integer :: k

    dztlm  = zh(1,1,kcm1tlm)/(float(nktlm)-0.5)
    rdztlm = 1.0/dztlm

    allocate( uhc(ib:ie) , ufc(ib:ie+1) , vhc(jb:je) , vfc(jb:je+1) )
    uhc = uh ; ufc = uf ; vhc = vh ; vfc = vf

    allocate( utlm(ib:ie+1,jb:je,nktlm) , vtlm(ib:ie,jb:je+1,nktlm) )
    allocate( wtlm(ib:ie,jb:je,nktlm) , nut_tlm(ib:ie,jb:je,nktlm) )
    allocate( t13tlm(ib:ie+1,jb:je+1,nktlm) , t23tlm(ib:ie+1,jb:je+1,nktlm) )
    utlm = 0.0 ; vtlm = 0.0 ; wtlm = 0.0 ; nut_tlm = 0.0 ; t13tlm = 0.0 ; t23tlm = 0.0
    allocate( upg(ib:ie+1,jb:je+1) , vpg(ib:ie+1,jb:je+1) , lsu(ib:ie+1,jb:je+1) , lsv(ib:ie+1,jb:je+1) )
    upg = 0.0 ; vpg = 0.0 ; lsu = 0.0 ; lsv = 0.0
    allocate( ust_tlm(ib:ie,jb:je) , u1t(ib:ie,jb:je) , v1t(ib:ie,jb:je) , s1t(ib:ie,jb:je) )
    allocate( zntt(ib:ie,jb:je) , zat(ib:ie,jb:je) , cdt(ib:ie,jb:je) , cht(ib:ie,jb:je) , cqt(ib:ie,jb:je) )
    allocate( u10t(ibl:iel,jbl:jel) , v10t(ibl:iel,jbl:jel) , s10t(ibl:iel,jbl:jel) )
    ust_tlm = 0.0 ; u1t = 0.0 ; v1t = 0.0 ; s1t = 0.0 ; zntt = 0.0 ; cdt = 0.0 ; cht = 0.0 ; cqt = 0.0
    u10t = 0.0 ; v10t = 0.0 ; s10t = 0.0
    zat = (float(tlm_kref)-0.5)*dztlm
    allocate( difu(ib:ie+1,jb:je+1,nktlm) , difv(ib:ie+1,jb:je+1,nktlm) )
    allocate( u0s(ib:ie+1,jb:je+1,nktlm) , v0s(ib:ie+1,jb:je+1,nktlm) )
    allocate( tu(ib:ie+1,jb:je+1,nktlm) , tv(ib:ie+1,jb:je+1,nktlm) , fz(ib:ie+1,jb:je+1,nktlm) )
    allocate( fx(ib:ie+1,jb:je+1) , fy(ib:ie+1,jb:je+1) , s13(ib:ie+1,jb:je+1) , s23(ib:ie+1,jb:je+1) )
    difu = 0.0 ; difv = 0.0 ; u0s = 0.0 ; v0s = 0.0 ; tu = 0.0 ; tv = 0.0 ; fz = 0.0
    fx = 0.0 ; fy = 0.0 ; s13 = 0.0 ; s23 = 0.0

    if( dowr )then
      write(outfile,*)
      write(outfile,*) '  thin-boundary-layer model (tlm.F):'
      write(outfile,*) '    nktlm,dztlm = ',nktlm,dztlm
      write(outfile,*) '    top of the TLM = model level ',kcm1tlm,' z = ',zh(1,1,kcm1tlm)
      write(outfile,*) '    log-law reference level ',tlm_kref,' z = ',zat(1,1)
      write(outfile,*) '    k, z(u,v), z(w,nu):'
      do k=1,nktlm
        write(outfile,*) k,(float(k)-0.5)*dztlm,float(k-1)*dztlm
      enddo
      write(outfile,*)
    endif

    end subroutine tlm_init

!-----------------------------------------------------------------------
!  initial state (unless read from a restart file):  the model wind at
!  level kcm1tlm at every TLM level

    subroutine tlm_start(ua,va)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj,myid
    implicit none
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
    integer :: i,j,k

    if( .not. tlm_loaded )then
      if( myid.eq.0 ) print *,'  tlm_start:  TLM wind set to the model wind at level ',kcm1tlm
      do k=1,nktlm
        do j=1,nj
        do i=1,ni+1
          utlm(i,j,k) = ua(i,j,kcm1tlm)
        enddo
        enddo
        do j=1,nj+1
        do i=1,ni
          vtlm(i,j,k) = va(i,j,kcm1tlm)
        enddo
        enddo
      enddo
    else
      if( myid.eq.0 ) print *,'  tlm_start:  TLM wind from the restart file '
    endif
    call halo(utlm,1,0,nktlm)
    call halo(vtlm,0,1,nktlm)
    call continuity
    have_diag = .false.

    end subroutine tlm_start

!-----------------------------------------------------------------------
!  before sfc_and_turb:  whether the TLM steps forward on this call, and
!  the large-scale pressure gradient at the lowest model level (the same
!  values solve1 uses)

    subroutine tlm_prepare(dosolve,u0,v0,ulspg,vlspg)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj,lspgrad,fcor,umove,vmove
    implicit none
    logical, intent(in) :: dosolve
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u0
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v0
    real, intent(in), dimension(kb:ke) :: ulspg,vlspg
    integer :: i,j

    dosolve_tlm = dosolve
    lsu = 0.0
    lsv = 0.0
    if( lspgrad.eq.1 )then
      !$omp parallel do default(shared) private(i,j)
      do j=1,nj+1
      do i=1,ni+1
        lsu(i,j) = -fcor*( 0.25*( (v0(i  ,j,1)+v0(i  ,j+1,1))   &
                                 +(v0(i-1,j,1)+v0(i-1,j+1,1)) ) + vmove )
        lsv(i,j) =  fcor*( 0.25*( (u0(i,j  ,1)+u0(i+1,j  ,1))   &
                                 +(u0(i,j-1,1)+u0(i+1,j-1,1)) ) + umove )
      enddo
      enddo
    elseif( lspgrad.ge.2 )then
      lsu = ulspg(1)
      lsv = vlspg(1)
    endif

    end subroutine tlm_prepare

!-----------------------------------------------------------------------
!  pressure-gradient acceleration at the lowest model level, as for the
!  ud_pgrad budget:  tendency before the acoustic step (last RK stage) ...

    subroutine tlm_pg_save(uten,vten)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj
    implicit none
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: uten
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: vten
    integer :: i,j

    !$omp parallel do default(shared) private(i,j)
    do j=1,nj+1
    do i=1,ni+1
      if( j.le.nj ) upg(i,j) = uten(i,j,1)
      if( i.le.ni ) vpg(i,j) = vten(i,j,1)
    enddo
    enddo

    end subroutine tlm_pg_save

!  ... and the change over the step minus that tendency

    subroutine tlm_pg_diff(dt,ua,u3d,va,v3d)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj
    implicit none
    real, intent(in) :: dt
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua,u3d
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va,v3d
    integer :: i,j
    real :: rdt

    rdt = 1.0/dt
    !$omp parallel do default(shared) private(i,j)
    do j=1,nj+1
    do i=1,ni+1
      if( j.le.nj ) upg(i,j) = (u3d(i,j,1)-ua(i,j,1))*rdt - upg(i,j)
      if( i.le.ni ) vpg(i,j) = (v3d(i,j,1)-va(i,j,1))*rdt - vpg(i,j)
    enddo
    enddo

    end subroutine tlm_pg_diff

!-----------------------------------------------------------------------
!  automove changed umove,vmove:  the TLM wind is relative to the domain

    subroutine tlm_shift(du,dv)
    implicit none
    real, intent(in) :: du,dv
    if( .not. allocated(utlm) ) return
    utlm = utlm + du
    vtlm = vtlm + dv
    end subroutine tlm_shift

!-----------------------------------------------------------------------
!  one call per sfc_and_turb:  advance (if dosolve) and then compute the
!  TLM diagnostics (eddy viscosity, surface stress) from the new state

    subroutine tlm_step(dt,xh,xland,znt,ua,va,mu,mv)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj,umove,vmove,timestats,time_turb,mytime
    implicit none
    real, intent(in) :: dt
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(ib:ie,jb:je) :: xland,znt
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
    ! buildings (ib_init = 7):  mask at the lowest model level;  columns
    ! under a building are relaxed toward the ground velocity
    real, intent(in), optional, dimension(ib:ie+1,jb:je) :: mu
    real, intent(in), optional, dimension(ib:ie,jb:je+1) :: mv
    integer :: i,j,k

    if( dosolve_tlm )then
      if( .not. have_diag ) call diag(xh,xland,znt)
      call advance(dt,ua,va)
      if( present(mu) .and. present(mv) )then
        !$omp parallel do default(shared) private(i,j,k)
        do k=1,nktlm
          do j=1,nj
          do i=1,ni+1
            if( mu(i,j).gt.0.0 ) utlm(i,j,k) = utlm(i,j,k) + min(1.0,mu(i,j))*(-umove-utlm(i,j,k))
          enddo
          enddo
          do j=1,nj+1
          do i=1,ni
            if( mv(i,j).gt.0.0 ) vtlm(i,j,k) = vtlm(i,j,k) + min(1.0,mv(i,j))*(-vmove-vtlm(i,j,k))
          enddo
          enddo
        enddo
        call halo(utlm,1,0,nktlm)
        call halo(vtlm,0,1,nktlm)
        ! w from the new winds (as tlm_start does after a restart)
        call continuity
      endif
    endif
    call diag(xh,xland,znt)
    have_diag = .true.
    if(timestats.ge.1) time_turb=time_turb+mytime()

    end subroutine tlm_step

!-----------------------------------------------------------------------
!  replace the model's surface stress (right after gettau):  t13,t23
!  hold rho*stress;  stau is the kinematic stress magnitude

    subroutine tlm_stress(rf,t13,t23,stau)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj
    implicit none
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: rf
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: t13,t23
    real, intent(inout), dimension(ib:ie,jb:je) :: stau
    integer :: i,j

    !$omp parallel do default(shared) private(i,j)
    do j=1,nj+1
    do i=1,ni+1
      t13(i,j,1) = t13tlm(i,j,1)*0.5*( rf(i-1,j,1)+rf(i,j,1) )
      t23(i,j,1) = t23tlm(i,j,1)*0.5*( rf(i,j-1,1)+rf(i,j,1) )
    enddo
    enddo
    !$omp parallel do default(shared) private(i,j)
    do j=1,nj
    do i=1,ni
      stau(i,j) = sqrt( (0.5*(t13tlm(i,j,1)+t13tlm(i+1,j,1)))**2  &
                       +(0.5*(t23tlm(i,j,1)+t23tlm(i,j+1,1)))**2 )
    enddo
    enddo

    end subroutine tlm_stress

!-----------------------------------------------------------------------
!  eddy viscosity and stresses from the current state

    subroutine diag(xh,xland,znt)
    use input, only : ib,ie,jb,je,ni,nj,umove,vmove
    use constants, only : karman
    use sfcphys_module, only : getcecd
    implicit none
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(ib:ie,jb:je) :: xland,znt

    integer :: i,j,k,kr
    real :: zk
    double precision :: a1,a2,a3,a4

    zntt = znt
    ! log law at the reference level, on private copies:
    IF( tlm_nu.eq.2 .or. tlm_bbc.eq.3 )THEN
      kr = tlm_kref
      !$omp parallel do default(shared) private(i,j)
      do j=0,nj+1
      do i=0,ni+1
        u1t(i,j) = 0.5*( utlm(i,j,kr)+utlm(i+1,j,kr) ) + umove
        v1t(i,j) = 0.5*( vtlm(i,j,kr)+vtlm(i,j+1,kr) ) + vmove
        s1t(i,j) = sqrt( u1t(i,j)**2 + v1t(i,j)**2 )
      enddo
      enddo
      a1 = 0.0d0 ; a2 = 0.0d0 ; a3 = 0.0d0 ; a4 = 0.0d0
      call getcecd(xh,u1t,v1t,s1t,zat,u10t,v10t,s10t,xland,zntt,ust_tlm,cdt,cht,cqt,a1,a2,a3,a4)
      call halo(ust_tlm,0,0,1)
    ENDIF
    call halo(zntt,0,0,1)

    !-------------------------------------
    ! k = 1 (the ground)

    IF( tlm_bbc.eq.2 )THEN
      ! no slip:  du/dz = u(1)/(0.5*dz)
      !$omp parallel do default(shared) private(i,j)
      do j=0,nj+2
      do i=0,ni+2
        s13(i,j) = 0.5*utlm(i,j,1)*2.0*rdztlm
        s23(i,j) = 0.5*vtlm(i,j,1)*2.0*rdztlm
      enddo
      enddo
    ELSE
      ! semi-slip
      !$omp parallel do default(shared) private(i,j)
      do j=0,nj+2
      do i=0,ni+2
        s13(i,j) = 0.5*0.5*(ust_tlm(i-1,j)+ust_tlm(i,j))/(karman*zntt(i,j))
        s23(i,j) = 0.5*0.5*(ust_tlm(i,j-1)+ust_tlm(i,j))/(karman*zntt(i,j))
      enddo
      enddo
    ENDIF
    call nut_level(1,0.0)

    IF( tlm_bbc.eq.2 )THEN
      !$omp parallel do default(shared) private(i,j)
      do j=1,nj+1
      do i=1,ni+1
        t13tlm(i,j,1) = 2.0*0.5*(nut_tlm(i-1,j,1)+nut_tlm(i,j,1))*s13(i,j)
        t23tlm(i,j,1) = 2.0*0.5*(nut_tlm(i,j-1,1)+nut_tlm(i,j,1))*s23(i,j)
      enddo
      enddo
    ELSE
      !$omp parallel do default(shared) private(i,j)
      do j=1,nj+1
      do i=1,ni+1
        t13tlm(i,j,1) = 0.5*( (ust_tlm(i-1,j)**2)*(u1t(i-1,j)/max(s1t(i-1,j),0.01))    &
                             +(ust_tlm(i  ,j)**2)*(u1t(i  ,j)/max(s1t(i  ,j),0.01)) )
        t23tlm(i,j,1) = 0.5*( (ust_tlm(i,j-1)**2)*(v1t(i,j-1)/max(s1t(i,j-1),0.01))    &
                             +(ust_tlm(i,j  )**2)*(v1t(i,j  )/max(s1t(i,j  ),0.01)) )
      enddo
      enddo
    ENDIF

    !-------------------------------------
    ! k = 2..nktlm (horizontal strain is neglected)

    do k=2,nktlm
      zk = float(k-1)*dztlm
      !$omp parallel do default(shared) private(i,j)
      do j=0,nj+2
      do i=0,ni+2
        s13(i,j) = 0.5*(utlm(i,j,k)-utlm(i,j,k-1))*rdztlm
        s23(i,j) = 0.5*(vtlm(i,j,k)-vtlm(i,j,k-1))*rdztlm
      enddo
      enddo
      call nut_level(k,zk)
      !$omp parallel do default(shared) private(i,j)
      do j=1,nj+1
      do i=1,ni+1
        t13tlm(i,j,k) = 2.0*0.5*(nut_tlm(i-1,j,k)+nut_tlm(i,j,k))*s13(i,j)
        t23tlm(i,j,k) = 2.0*0.5*(nut_tlm(i,j-1,k)+nut_tlm(i,j,k))*s23(i,j)
      enddo
      enddo
    enddo

    CONTAINS

      subroutine nut_level(k,z)
      integer, intent(in) :: k
      real, intent(in) :: z
      integer :: i,j
      real :: tmp13,tmp23,def
      if( tlm_nu.eq.1 )then
        !$omp parallel do default(shared) private(i,j,tmp13,tmp23,def)
        do j=0,nj+1
        do i=0,ni+1
          tmp13 = 0.5*( s13(i,j)**2 + s13(i+1,j)**2 )
          tmp23 = 0.5*( s23(i,j)**2 + s23(i,j+1)**2 )
          def = 4.0*(tmp13 + tmp23)
          nut_tlm(i,j,k) = ((karman*(z+zntt(i,j)))**2)*sqrt(max(1.0e-10,def))
        enddo
        enddo
      else
        !$omp parallel do default(shared) private(i,j)
        do j=0,nj+1
        do i=0,ni+1
          nut_tlm(i,j,k) = ust_tlm(i,j)*karman*(z+zntt(i,j))
        enddo
        enddo
      endif
      end subroutine nut_level

    end subroutine diag

!-----------------------------------------------------------------------
!  one model time step of the TLM

    subroutine advance(dt,ua,va)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj
    use constants, only : nrkmax
#ifdef MPI
    use mpi
#endif
    implicit none
    real, intent(in) :: dt
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va

    integer :: i,j,k,n,niter,nrk,ierr
    real :: tema,temc,rdt,crmax,dtadv,dts,rdtadv
    real, dimension(nktlm) :: e,f,x

    rdt  = 1.0/dt
    tema = -0.5*dt*rdztlm*rdztlm
    temc = dt*rdztlm

    !---------------------------------------------------------------
    ! implicit vertical diffusion over dt (as a tendency), with the
    ! model wind at level kcm1tlm at the top (level nktlm)

    !$omp parallel do default(shared) private(i,j,k,e,f,x)
    do j=1,nj
    do i=1,ni+1
      call tridiag(nut_tlm(i-1,j,:),nut_tlm(i,j,:),utlm(i,j,:),t13tlm(i,j,1),ua(i,j,kcm1tlm),e,f,x)
      do k=1,nktlm-1
        difu(i,j,k) = (x(k)-utlm(i,j,k))*rdt
      enddo
    enddo
    enddo
    !$omp parallel do default(shared) private(i,j,k,e,f,x)
    do j=1,nj+1
    do i=1,ni
      call tridiag(nut_tlm(i,j-1,:),nut_tlm(i,j,:),vtlm(i,j,:),t23tlm(i,j,1),va(i,j,kcm1tlm),e,f,x)
      do k=1,nktlm-1
        difv(i,j,k) = (x(k)-vtlm(i,j,k))*rdt
      enddo
    enddo
    enddo

    !---------------------------------------------------------------
    ! advection etc:  RK sub-steps, with the vertical Courant number
    ! <= 0.5 per sub-step (as in r19:  niter = 2*int(crmax+1))

    crmax = 0.0
    !$omp parallel do default(shared) private(i,j,k) reduction(max:crmax)
    do k=2,nktlm
    do j=1,nj
    do i=1,ni
      crmax = max( crmax , abs(wtlm(i,j,k))*dt*rdztlm )
    enddo
    enddo
    enddo
#ifdef MPI
    call MPI_ALLREDUCE(MPI_IN_PLACE,crmax,1,MPI_REAL,MPI_MAX,MPI_COMM_WORLD,ierr)
#endif
    niter = max( 1 , int(crmax+1.0)*2 )
    dtadv = dt/float(niter)
    rdtadv = 1.0/dtadv

    subloop:  &
    DO n=1,niter

      !$omp parallel do default(shared) private(i,j,k)
      do k=1,nktlm
        do j=1,nj
        do i=1,ni+1
          u0s(i,j,k) = utlm(i,j,k)
        enddo
        enddo
        do j=1,nj+1
        do i=1,ni
          v0s(i,j,k) = vtlm(i,j,k)
        enddo
        enddo
      enddo

      rkloop:  &
      DO nrk=1,nrkmax
        dts = dtadv/float(nrkmax+1-nrk)

        call tendencies

        !$omp parallel do default(shared) private(i,j,k)
        do k=1,nktlm-1
          do j=1,nj
          do i=1,ni+1
            utlm(i,j,k) = u0s(i,j,k) + dts*( tu(i,j,k) + difu(i,j,k) + upg(i,j) + lsu(i,j) )
          enddo
          enddo
          do j=1,nj+1
          do i=1,ni
            vtlm(i,j,k) = v0s(i,j,k) + dts*( tv(i,j,k) + difv(i,j,k) + vpg(i,j) + lsv(i,j) )
          enddo
          enddo
        enddo
        ! top:  relax to the model wind (equal to it after the last stage)
        k = nktlm
        !$omp parallel do default(shared) private(i,j)
        do j=1,nj+1
          if( j.le.nj )then
            do i=1,ni+1
              utlm(i,j,k) = u0s(i,j,k) + dts*(ua(i,j,kcm1tlm)-u0s(i,j,k))*rdtadv
            enddo
          endif
          do i=1,ni
            vtlm(i,j,k) = v0s(i,j,k) + dts*(va(i,j,kcm1tlm)-v0s(i,j,k))*rdtadv
          enddo
        enddo

        call halo(utlm,1,0,nktlm)
        call halo(vtlm,0,1,nktlm)
        call continuity

      ENDDO  rkloop

    ENDDO  subloop

    CONTAINS

      ! Thomas algorithm for one column (u or v point):  nl,nr are the
      ! eddy viscosities of the two neighbouring scalar columns, s the
      ! state, tau the surface stress (semi-slip), top the model wind
      subroutine tridiag(nl,nr,s,tau,top,e,f,x)
      real, intent(in), dimension(nktlm) :: nl,nr,s
      real, intent(in) :: tau,top
      real, intent(out), dimension(nktlm) :: e,f,x
      integer :: k
      real :: r1,r2,cfa,cfb,cfc,cfd,tem
      r1 = nl(1)+nr(1)
      r2 = nl(2)+nr(2)
      cfc = tema*r2
      if( tlm_bbc.eq.2 )then
        cfb = 1.0 - cfc - 2.0*tema*r1
        cfd = s(1)
      else
        cfb = 1.0 - cfc
        cfd = s(1) - temc*tau
      endif
      tem = 1.0/cfb
      e(1) = -cfc*tem
      f(1) =  cfd*tem
      do k=2,nktlm-1
        r1 = nl(k  )+nr(k  )
        r2 = nl(k+1)+nr(k+1)
        cfa = tema*r1
        cfc = tema*r2
        cfb = 1.0 - cfa - cfc
        cfd = s(k)
        tem = 1.0/(cfa*e(k-1)+cfb)
        e(k) = -cfc*tem
        f(k) = (cfd-cfa*f(k-1))*tem
      enddo
      x(nktlm) = top
      do k=nktlm-1,1,-1
        x(k) = e(k)*x(k+1)+f(k)
      enddo
      end subroutine tridiag

    end subroutine advance

!-----------------------------------------------------------------------
!  advection, Coriolis:  tu, tv at k = 1..nktlm-1 from the current state

    subroutine tendencies
    use input, only : ib,ie,jb,je,ni,nj,rdx,rdy,icor,fcor,umove,vmove,  &
                      wbc,ebc,sbc,nbc,ibw,ibe,ibs,ibn
    implicit none

    integer :: i,j,k
    real :: ubar,vbar,wbar,cor
    logical :: doitw,doite,doits,doitn

    doitw = ( wbc.eq.2 .and. ibw.eq.1 )
    doite = ( ebc.eq.2 .and. ibe.eq.1 )
    doits = ( sbc.eq.2 .and. ibs.eq.1 )
    doitn = ( nbc.eq.2 .and. ibn.eq.1 )
    cor = 0.0
    if( icor.eq.1 ) cor = fcor

    !=========================  u  =========================

    ! vertical fluxes at w levels k = 2..nktlm (u points):
    !$omp parallel do default(shared) private(i,j,k,wbar)
    do k=2,nktlm
    do j=1,nj
    do i=1,ni+1
      wbar = 0.5*(wtlm(i,j,k)+wtlm(i-1,j,k))
      fz(i,j,k) = wbar*vflux(utlm(i,j,max(k-3,1)),utlm(i,j,max(k-2,1)),utlm(i,j,k-1),  &
                             utlm(i,j,k),utlm(i,j,min(k+1,nktlm)),utlm(i,j,min(k+2,nktlm)),k,wbar)
    enddo
    enddo
    enddo

    do k=1,nktlm-1
      ! x fluxes at scalar points i = 0..ni+1:
      !$omp parallel do default(shared) private(i,j,ubar)
      do j=1,nj
      do i=0,ni+1
        ubar = 0.5*(utlm(i,j,k)+utlm(i+1,j,k))
        if( ubar.ge.0.0 )then
          fx(i,j) = ubar*flx5(utlm(i-2,j,k),utlm(i-1,j,k),utlm(i  ,j,k),utlm(i+1,j,k),utlm(i+2,j,k))
        else
          fx(i,j) = ubar*flx5(utlm(i+3,j,k),utlm(i+2,j,k),utlm(i+1,j,k),utlm(i  ,j,k),utlm(i-1,j,k))
        endif
      enddo
      enddo
      ! y fluxes at corners j = 1..nj+1:
      !$omp parallel do default(shared) private(i,j,vbar)
      do j=1,nj+1
      do i=1,ni+1
        vbar = 0.5*(vtlm(i,j,k)+vtlm(i-1,j,k))
        if( vbar.ge.0.0 )then
          fy(i,j) = vbar*flx5(utlm(i,j-3,k),utlm(i,j-2,k),utlm(i,j-1,k),utlm(i,j  ,k),utlm(i,j+1,k))
        else
          fy(i,j) = vbar*flx5(utlm(i,j+2,k),utlm(i,j+1,k),utlm(i,j  ,k),utlm(i,j-1,k),utlm(i,j-2,k))
        endif
      enddo
      enddo
      ! open boundaries (as advu):
      if( doits )then
        do i=1,ni+1
          if( (vtlm(i,1,k)+vtlm(i-1,1,k)).ge.0.0 ) fy(i,1) = fy(i,2)
        enddo
      endif
      if( doitn )then
        do i=1,ni+1
          if( (vtlm(i,nj+1,k)+vtlm(i-1,nj+1,k)).le.0.0 ) fy(i,nj+1) = fy(i,nj)
        enddo
      endif

      !$omp parallel do default(shared) private(i,j)
      do j=1,nj
      do i=1,ni+1
        tu(i,j,k) = -(fx(i,j)-fx(i-1,j))*rdx*ufc(i)                      &
                    -(fy(i,j+1)-fy(i,j))*rdy*vhc(j)                      &
                    -(fz(i,j,k+1)-merge(fz(i,j,k),0.0,k.gt.1))*rdztlm   &
                    +cor*( 0.25*( (vtlm(i  ,j,k)+vtlm(i  ,j+1,k))       &
                                 +(vtlm(i-1,j,k)+vtlm(i-1,j+1,k)) ) + vmove )
      enddo
      enddo
      if( doits )then
        j = 1
        do i=1,ni+1
          if( (vtlm(i,1,k)+vtlm(i-1,1,k)).ge.0.0 )                     &
            tu(i,j,k) = tu(i,j,k)-utlm(i,j,k)*0.5*(                     &
                          (vtlm(i-1,j+1,k)-vtlm(i-1,j,k))               &
                         +(vtlm(i  ,j+1,k)-vtlm(i  ,j,k)) )*rdy*vhc(j)
        enddo
      endif
      if( doitn )then
        j = nj
        do i=1,ni+1
          if( (vtlm(i,nj+1,k)+vtlm(i-1,nj+1,k)).le.0.0 )               &
            tu(i,j,k) = tu(i,j,k)-utlm(i,j,k)*0.5*(                     &
                          (vtlm(i-1,j+1,k)-vtlm(i-1,j,k))               &
                         +(vtlm(i  ,j+1,k)-vtlm(i  ,j,k)) )*rdy*vhc(j)
        enddo
      endif
    enddo

    !=========================  v  =========================

    !$omp parallel do default(shared) private(i,j,k,wbar)
    do k=2,nktlm
    do j=1,nj+1
    do i=1,ni
      wbar = 0.5*(wtlm(i,j,k)+wtlm(i,j-1,k))
      fz(i,j,k) = wbar*vflux(vtlm(i,j,max(k-3,1)),vtlm(i,j,max(k-2,1)),vtlm(i,j,k-1),  &
                             vtlm(i,j,k),vtlm(i,j,min(k+1,nktlm)),vtlm(i,j,min(k+2,nktlm)),k,wbar)
    enddo
    enddo
    enddo

    do k=1,nktlm-1
      ! x fluxes at corners i = 1..ni+1:
      !$omp parallel do default(shared) private(i,j,ubar)
      do j=1,nj+1
      do i=1,ni+1
        ubar = 0.5*(utlm(i,j,k)+utlm(i,j-1,k))
        if( ubar.ge.0.0 )then
          fx(i,j) = ubar*flx5(vtlm(i-3,j,k),vtlm(i-2,j,k),vtlm(i-1,j,k),vtlm(i  ,j,k),vtlm(i+1,j,k))
        else
          fx(i,j) = ubar*flx5(vtlm(i+2,j,k),vtlm(i+1,j,k),vtlm(i  ,j,k),vtlm(i-1,j,k),vtlm(i-2,j,k))
        endif
      enddo
      enddo
      ! y fluxes at scalar points j = 0..nj+1:
      !$omp parallel do default(shared) private(i,j,vbar)
      do j=0,nj+1
      do i=1,ni
        vbar = 0.5*(vtlm(i,j,k)+vtlm(i,j+1,k))
        if( vbar.ge.0.0 )then
          fy(i,j) = vbar*flx5(vtlm(i,j-2,k),vtlm(i,j-1,k),vtlm(i,j  ,k),vtlm(i,j+1,k),vtlm(i,j+2,k))
        else
          fy(i,j) = vbar*flx5(vtlm(i,j+3,k),vtlm(i,j+2,k),vtlm(i,j+1,k),vtlm(i,j  ,k),vtlm(i,j-1,k))
        endif
      enddo
      enddo
      ! open boundaries (as advv):
      if( doitw )then
        do j=1,nj+1
          if( (utlm(1,j,k)+utlm(1,j-1,k)).ge.0.0 ) fx(1,j) = fx(2,j)
        enddo
      endif
      if( doite )then
        do j=1,nj+1
          if( (utlm(ni+1,j,k)+utlm(ni+1,j-1,k)).le.0.0 ) fx(ni+1,j) = fx(ni,j)
        enddo
      endif

      !$omp parallel do default(shared) private(i,j)
      do j=1,nj+1
      do i=1,ni
        tv(i,j,k) = -(fx(i+1,j)-fx(i,j))*rdx*uhc(i)                      &
                    -(fy(i,j)-fy(i,j-1))*rdy*vfc(j)                      &
                    -(fz(i,j,k+1)-merge(fz(i,j,k),0.0,k.gt.1))*rdztlm   &
                    -cor*( 0.25*( (utlm(i,j  ,k)+utlm(i+1,j  ,k))       &
                                 +(utlm(i,j-1,k)+utlm(i+1,j-1,k)) ) + umove )
      enddo
      enddo
      if( doitw )then
        i = 1
        do j=1,nj+1
          if( (utlm(1,j,k)+utlm(1,j-1,k)).ge.0.0 )                     &
            tv(i,j,k) = tv(i,j,k)-vtlm(i,j,k)*0.5*(                     &
                          (utlm(i+1,j-1,k)-utlm(i,j-1,k))               &
                         +(utlm(i+1,j  ,k)-utlm(i,j  ,k)) )*rdx*uhc(i)
        enddo
      endif
      if( doite )then
        i = ni
        do j=1,nj+1
          if( (utlm(ni+1,j,k)+utlm(ni+1,j-1,k)).le.0.0 )               &
            tv(i,j,k) = tv(i,j,k)-vtlm(i,j,k)*0.5*(                     &
                          (utlm(i+1,j-1,k)-utlm(i,j-1,k))               &
                         +(utlm(i+1,j  ,k)-utlm(i,j  ,k)) )*rdx*uhc(i)
        enddo
      endif
    enddo

    end subroutine tendencies

!-----------------------------------------------------------------------
!  vertical flux of s at w level k (k = 2..nktlm), as in r19:  5th order
!  inside, 3rd order next to the ends, 2nd order (centered) at the ends;
!  sm3..sp2 = s(k-3..k+2) (indices outside 1..nktlm are not used)

    real function vflux(sm3,sm2,sm1,s0,sp1,sp2,k,w)
    implicit none
    real, intent(in) :: sm3,sm2,sm1,s0,sp1,sp2
    integer, intent(in) :: k
    real, intent(in) :: w
    if( w.ge.0.0 )then
      if( k.eq.2 )then
        vflux = 0.5*sm1+0.5*s0
      elseif( k.eq.3 .or. k.eq.nktlm )then
        vflux = flx3(sm2,sm1,s0)
      else
        vflux = flx5(sm3,sm2,sm1,s0,sp1)
      endif
    else
      if( k.eq.nktlm )then
        vflux = 0.5*sm1+0.5*s0
      elseif( k.eq.2 .or. k.eq.nktlm-1 )then
        vflux = flx3(sp1,s0,sm1)
      else
        vflux = flx5(sp2,sp1,s0,sm1,sm2)
      endif
    endif
    end function vflux

!-----------------------------------------------------------------------
!  wtlm from continuity (zero at the ground)

    subroutine continuity
    use input, only : ni,nj,rdx,rdy
    implicit none
    integer :: i,j,k
    !$omp parallel do default(shared) private(i,j,k)
    do j=0,nj+1
    do i=0,ni+1
      wtlm(i,j,1) = 0.0
      do k=2,nktlm
        wtlm(i,j,k) = wtlm(i,j,k-1)                                       &
                     -( (utlm(i+1,j,k-1)-utlm(i,j,k-1))*rdx*uhc(i)        &
                       +(vtlm(i,j+1,k-1)-vtlm(i,j,k-1))*rdy*vhc(j) )*dztlm
      enddo
    enddo
    enddo
    end subroutine continuity

!-----------------------------------------------------------------------
!  halo points of a(ib:ie+sx,jb:je+sy,nz):  neighbours' values, or (at
!  open boundaries) the edge value;  periodic in serial runs

    subroutine halo(a,sx,sy,nz)
    use input, only : ib,ie,jb,je,ni,nj,ngxy,wbc,ebc,sbc,nbc,ibw,ibe,ibs,ibn, &
                      mywest,myeast,mysouth,mynorth
#ifdef MPI
    use mpi
#endif
    implicit none
    integer, intent(in) :: sx,sy,nz
    real, intent(inout), dimension(ib:ie+sx,jb:je+sy,nz) :: a

    integer :: i,j,k,g,ng
#ifdef MPI
    integer :: west,east,south,north,cnt,ierr
    real, allocatable, dimension(:,:,:) :: sb,rb
#endif

    ng = ngxy

    !------------------------------ x ------------------------------
#ifdef MPI
    west = MPI_PROC_NULL
    east = MPI_PROC_NULL
    if( ibw.eq.0 ) west = mywest
    if( ibe.eq.0 ) east = myeast
    allocate( sb(ng,nj+sy,nz) , rb(ng,nj+sy,nz) )
    cnt = ng*(nj+sy)*nz
    ! to the east (their west halo), from the west:
    do k=1,nz
    do j=1,nj+sy
    do g=1,ng
      sb(g,j,k) = a(ni-ng+g,j,k)
    enddo
    enddo
    enddo
    call MPI_SENDRECV(sb,cnt,MPI_REAL,east,8101,rb,cnt,MPI_REAL,west,8101,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    if( west.ne.MPI_PROC_NULL )then
      do k=1,nz
      do j=1,nj+sy
      do g=1,ng
        a(-ng+g,j,k) = rb(g,j,k)
      enddo
      enddo
      enddo
    endif
    ! to the west (their east halo), from the east:
    do k=1,nz
    do j=1,nj+sy
    do g=1,ng
      sb(g,j,k) = a(sx+g,j,k)
    enddo
    enddo
    enddo
    call MPI_SENDRECV(sb,cnt,MPI_REAL,west,8102,rb,cnt,MPI_REAL,east,8102,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    if( east.ne.MPI_PROC_NULL )then
      do k=1,nz
      do j=1,nj+sy
      do g=1,ng
        a(ni+sx+g,j,k) = rb(g,j,k)
      enddo
      enddo
      enddo
    endif
    deallocate( sb , rb )
#else
    if( wbc.eq.1 )then
      do k=1,nz
      do j=1,nj+sy
      do g=1,ng
        a(1-g,j,k) = a(ni+1-g,j,k)
        a(ni+sx+g,j,k) = a(sx+g,j,k)
      enddo
      enddo
      enddo
    endif
#endif
    if( ibw.eq.1 )then
      do k=1,nz
      do j=1,nj+sy
      do g=1,ng
        a(1-g,j,k) = a(1,j,k)
      enddo
      enddo
      enddo
    endif
    if( ibe.eq.1 )then
      do k=1,nz
      do j=1,nj+sy
      do g=1,ng
        a(ni+sx+g,j,k) = a(ni+sx,j,k)
      enddo
      enddo
      enddo
    endif

    !------------------------------ y ------------------------------
#ifdef MPI
    south = MPI_PROC_NULL
    north = MPI_PROC_NULL
    if( ibs.eq.0 ) south = mysouth
    if( ibn.eq.0 ) north = mynorth
    allocate( sb(ib:ie+sx,ng,nz) , rb(ib:ie+sx,ng,nz) )
    cnt = (ie+sx-ib+1)*ng*nz
    do k=1,nz
    do g=1,ng
    do i=ib,ie+sx
      sb(i,g,k) = a(i,nj-ng+g,k)
    enddo
    enddo
    enddo
    call MPI_SENDRECV(sb,cnt,MPI_REAL,north,8103,rb,cnt,MPI_REAL,south,8103,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    if( south.ne.MPI_PROC_NULL )then
      do k=1,nz
      do g=1,ng
      do i=ib,ie+sx
        a(i,-ng+g,k) = rb(i,g,k)
      enddo
      enddo
      enddo
    endif
    do k=1,nz
    do g=1,ng
    do i=ib,ie+sx
      sb(i,g,k) = a(i,sy+g,k)
    enddo
    enddo
    enddo
    call MPI_SENDRECV(sb,cnt,MPI_REAL,south,8104,rb,cnt,MPI_REAL,north,8104,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    if( north.ne.MPI_PROC_NULL )then
      do k=1,nz
      do g=1,ng
      do i=ib,ie+sx
        a(i,nj+sy+g,k) = rb(i,g,k)
      enddo
      enddo
      enddo
    endif
    deallocate( sb , rb )
#else
    if( sbc.eq.1 )then
      do k=1,nz
      do g=1,ng
      do i=ib,ie+sx
        a(i,1-g,k) = a(i,nj+1-g,k)
        a(i,nj+sy+g,k) = a(i,sy+g,k)
      enddo
      enddo
      enddo
    endif
#endif
    if( ibs.eq.1 )then
      do k=1,nz
      do g=1,ng
      do i=ib,ie+sx
        a(i,1-g,k) = a(i,1,k)
      enddo
      enddo
      enddo
    endif
    if( ibn.eq.1 )then
      do k=1,nz
      do g=1,ng
      do i=ib,ie+sx
        a(i,nj+sy+g,k) = a(i,nj+sy,k)
      enddo
      enddo
      enddo
    endif

    end subroutine halo

!-----------------------------------------------------------------------
!  5th- and 3rd-order fluxes (Wicker and Skamarock 2002);  copies of the
!  private functions in adv_routines.F

    real function flx3(s1,s2,s3)
    implicit none
    real, intent(in) :: s1,s2,s3
    flx3 = (  (-1.0/6.0)*s1  &
             +( 5.0/6.0)*s2  &
             +( 2.0/6.0)*s3  )
    end function flx3

    real function flx5(s1,s2,s3,s4,s5)
    implicit none
    real, intent(in) :: s1,s2,s3,s4,s5
    flx5 = (  (  2.0/60.0)*s1  &
             +(-13.0/60.0)*s2  &
             +( 47.0/60.0)*s3  &
             +( 27.0/60.0)*s4  &
             +( -3.0/60.0)*s5  )
    end function flx5

  end module tlm_module
