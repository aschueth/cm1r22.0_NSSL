!-----------------------------------------------------------------------
!
!  fsbm_cm1:  WRF's fast spectral bin microphysics (FSBM-2, Shpund et al.
!  2019, JGR 124;  module_mp_fast_sbm.F) in CM1  (ptype = 60)
!
!  Size distributions of liquid drops, ice crystals + snow, hail (or
!  graupel, sbm_hail = 0), each 33 mass-doubling bins, and of the
!  aerosol (43 bins), are advected by CM1 as moisture variables (q3d):
!  each bin of a hydrometeor holds its mass mixing ratio (kg/kg), each
!  aerosol bin a number per mass of air.  qc, qr, qi, qs, qg are the
!  sums over the bins (recomputed by the scheme every step);  they are
!  advected too, and give the condensate loading, radiation and output.
!  The bins are excluded from the loading (they are in the "particle
!  volume" range nvl1..nvl2).
!
!     q3d index:   1 qv  2 qc  3 qr  4 qi  5 qs  6 qg
!                  7..39 drops (l01..l33),  40..72 ice/snow (s01..s33),
!                  73..105 hail/graupel (h01..h33),  106..148 aerosol
!                  (a01..a43)
!
!  The scheme is called one row (j) at a time, with one halo point on
!  each side:  its ice nucleation uses the advective change of
!  temperature and ice supersaturation (centred differences of the
!  previous step's T and qv, and the winds).  CM1 calls the
!  microphysics before the halo exchanges of the time step are done, so
!  the fields needed from neighbours (previous T and qv, pressure,
!  Exner function, u, v) are exchanged here;  results do not depend on
!  the number of processors.  The previous step's theta and qv (the
!  scheme's th_old, qv_old) are carried here (and in restart files).
!
!  Namelist &sbm_params (all optional):
!    sbm_hail     1 = dense ice is hail (WRF default), 0 = graupel
!    sbm_aerosol  aerosol at the start:  1 = continental (default),
!                 2 = maritime, 0 = from xland (1 = land:  continental)
!    sbm_aero_bdy_nl 1 = reset the aerosol within 5 points of the lateral
!                 boundaries every step (WRF, outer domain);  0 (default)
!    sbm_output_bins 1 = write every bin to the 3-D output;  0 (default):
!                 only qc, qr, qi, qs, qg
!
!-----------------------------------------------------------------------

  module fsbm_cm1

  implicit none

  private
  public :: fsbm_params_read,fsbm_init,fsbm_driver,fsbm_dbz,fsbm_tho,fsbm_qvo,  &
            sbm_hail,sbm_aerosol,sbm_aero_bdy_nl,sbm_output_bins,nsbm_q,sbm_ibin1,sbm_nbin

  integer :: sbm_hail = 1
  integer :: sbm_aerosol = 1
  integer :: sbm_aero_bdy_nl = 0
  integer :: sbm_output_bins = 0
  namelist /sbm_params/ sbm_hail,sbm_aerosol,sbm_aero_bdy_nl,sbm_output_bins

  ! layout of q3d
  integer, parameter :: nsbm_q   = 148     ! numq
  integer, parameter :: sbm_ibin1 = 7      ! first bin variable
  integer, parameter :: sbm_nbin  = 142    ! bin variables (33*3 + 43)
  integer, parameter :: nchem = 143        ! WRF's scalar array (index 1 unused)
  integer, parameter :: qoff  = 5          ! q3d index = WRF scalar index + qoff

  ! previous step's theta (full) and qv:  the scheme's th_old, qv_old
  real, allocatable, dimension(:,:,:) :: fsbm_tho,fsbm_qvo
  ! halo exchange buffers (comm_module, prepcorners)
  real, allocatable, dimension(:) :: nw1,nw2,ne1,ne2,sw1,sw2,se1,se2
  real, allocatable, dimension(:,:) :: pw1,pw2,pe1,pe2,ps1,ps2,pn1,pn2
  integer, allocatable, dimension(:) :: reqs_p

  real :: dtset = -1.0

  CONTAINS

!-----------------------------------------------------------------------

  subroutine fsbm_params_read
  use input, only : myid
#ifdef MPI
  use mpi
#endif
  implicit none
  integer :: ios,ierr
  if( myid.eq.0 )then
    open(unit=20,file='namelist.input',form='formatted',status='old',iostat=ios)
    if( ios.eq.0 )then
      read(20,nml=sbm_params,iostat=ios)
      if( ios.gt.0 )then
        print *,'  error reading the sbm_params section of namelist.input '
        call stopcm1
      endif
      close(unit=20)
    endif
  endif
#ifdef MPI
  call MPI_BCAST(sbm_hail       ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sbm_aerosol    ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sbm_aero_bdy_nl,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sbm_output_bins,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
#endif
  if( sbm_hail.lt.0 .or. sbm_hail.gt.1 .or. sbm_aerosol.lt.0 .or. sbm_aerosol.gt.2 .or.  &
      sbm_aero_bdy_nl.lt.0 .or. sbm_aero_bdy_nl.gt.1 )then
    if( myid.eq.0 ) print *,'  sbm_params:  sbm_hail = 0..1, sbm_aerosol = 0..2, sbm_aero_bdy_nl = 0..1 '
    call stopcm1
  endif
  end subroutine fsbm_params_read

!-----------------------------------------------------------------------
!  allocate, read the lookup tables (SBM_input_33/ in the run directory)

  subroutine fsbm_init(dt)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nx,ny,myi,myj,wbc,sbc,kmt,imp,jmp,kmp,rmp,myid
  use module_mp_fast_sbm, only : fast_hucminit,hail_opt,cm1_ioff,cm1_joff,cm1_nxg,cm1_nyg,  &
                                 cm1_perx,cm1_pery,sbm_aero_bdy
  implicit none
  real, intent(in) :: dt
  logical :: there

  hail_opt = sbm_hail
  sbm_aero_bdy = sbm_aero_bdy_nl
  cm1_ioff = (myi-1)*ni
  cm1_joff = (myj-1)*nj
  cm1_nxg = nx
  cm1_nyg = ny
  cm1_perx = ( wbc.eq.1 )
  cm1_pery = ( sbc.eq.1 )

  allocate( fsbm_tho(ib:ie,jb:je,kb:ke) , fsbm_qvo(ib:ie,jb:je,kb:ke) )
  fsbm_tho = 0.0
  fsbm_qvo = 0.0
  allocate( nw1(kmt),nw2(kmt),ne1(kmt),ne2(kmt),sw1(kmt),sw2(kmt),se1(kmt),se2(kmt) )
  allocate( pw1(jmp,kmp),pw2(jmp,kmp),pe1(jmp,kmp),pe2(jmp,kmp) )
  allocate( ps1(imp,kmp),ps2(imp,kmp),pn1(imp,kmp),pn2(imp,kmp) )
  allocate( reqs_p(rmp) )

  if( myid.eq.0 )then
    inquire(file='SBM_input_33/BLKD_SDC.dat',exist=there)
    if( .not. there )then
      print *
      print *,'  ptype = 60 (fast SBM) needs the directory SBM_input_33 in the run directory '
      print *,'  (WRF lookup tables:  https://www2.mmm.ucar.edu/wrf/src/wrf_files/SBM_input_33.tgz) '
      print *
      call stopcm1
    endif
  endif
  call fast_hucminit(dt)
  dtset = dt

  end subroutine fsbm_init

!-----------------------------------------------------------------------
!  one time step:  q3d (bins, qv, bulk sums), theta (th3d) updated;
!  surface precipitation added to rain (cm) and prate (kg/m2/s)

  subroutine fsbm_driver(nstep,dt,u3d,v3d,w3d,th0,th3d,pi0,pp3d,prs,rho,rmh,xland,q3d,  &
                         rain,prate,ruh,rvh,train)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,numq,dx,dy,dz,nrain
  use constants, only : rd,reps
  use comm_module, only : prepcorners
  use module_mp_fast_sbm, only : fast_sbm,fsbm_set_dt
  implicit none
  integer, intent(in) :: nstep
  real, intent(in) :: dt
  real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
  real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th0,pi0,prs,rmh
  real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: th3d,pp3d,rho
  real, intent(in), dimension(ib:ie,jb:je) :: xland
  real, intent(inout), dimension(ib:ie,jb:je,kb:ke,numq) :: q3d
  real, intent(inout), dimension(ib:ie,jb:je,nrain) :: rain
  real, intent(inout), dimension(ib:ie,jb:je) :: prate
  real, intent(in), dimension(ib:ie) :: ruh
  real, intent(in), dimension(jb:je) :: rvh
  double precision, intent(inout) :: train

  ! neighbour fields (one halo point):  previous theta and qv, pressure,
  ! Exner function, u and v on their own faces
  real, allocatable, dimension(:,:,:) :: hth,hqv,hp,hpi,hu,hv
  ! one row j (and its neighbours j-1, j+1) in WRF's (i,k,j) order
  real, allocatable, dimension(:,:,:) :: sw,su,sv,sth,sthold,sqvold,srho,sp,spi,sdz,  &
                                         sqv,sqc,sqr,sqi,sqs,sqg,sqnc,sqnr,sqni,sqns,sqng,sqna
  real, allocatable, dimension(:,:,:,:) :: schem,sradar
  real, allocatable, dimension(:,:) :: sxland,sxlat,sxlon,srainnc,srainncv,ssnownc,ssnowncv,  &
                                       sgrpnc,sgrpncv,ssr
  integer, allocatable, dimension(:,:) :: sivg
  real, allocatable, dimension(:,:,:) :: thonew,qvonew
  integer :: i,j,k,jj,n
  real :: pmm
  logical :: newold

  if( dt.ne.dtset )then
    call fsbm_set_dt(dt)
    dtset = dt
  endif

  allocate( hth(ib:ie,jb:je,kb:ke) , hqv(ib:ie,jb:je,kb:ke) , hp(ib:ie,jb:je,kb:ke) ,  &
            hpi(ib:ie,jb:je,kb:ke) , hu(ib:ie,jb:je,kb:ke) , hv(ib:ie,jb:je,kb:ke) )
  hth = 0.0 ; hqv = 0.0 ; hp = 0.0 ; hpi = 0.0 ; hu = 0.0 ; hv = 0.0
  ! previous theta, qv:  the scheme's first step, or a restart that did
  ! not carry them (interpolated, or an older file):  the current values
  newold = ( nstep.le.1 .or. minval(fsbm_tho(1:ni,1:nj,1:nk)).le.0.0 )
  do k=1,nk
  do j=1,nj
  do i=1,ni
    if( newold )then
      ! the scheme sets th_old = theta, qv_old = qv on its first step
      hth(i,j,k) = th0(i,j,k)+th3d(i,j,k)
      hqv(i,j,k) = q3d(i,j,k,1)
    else
      hth(i,j,k) = fsbm_tho(i,j,k)
      hqv(i,j,k) = fsbm_qvo(i,j,k)
    endif
    hp(i,j,k)  = prs(i,j,k)
    hpi(i,j,k) = pi0(i,j,k)+pp3d(i,j,k)
    hu(i,j,k)  = u3d(i,j,k)
    hv(i,j,k)  = v3d(i,j,k)
  enddo
  enddo
  enddo
  call xs(hth) ; call xs(hqv) ; call xs(hp) ; call xs(hpi) ; call xs(hu) ; call xs(hv)

  allocate( thonew(ib:ie,jb:je,kb:ke) , qvonew(ib:ie,jb:je,kb:ke) )
  thonew = 0.0 ; qvonew = 0.0

  ! row arrays:  i = 0..ni+1,  k = 1..nk+1,  j = jj-1..jj+1
  allocate( sw(0:ni+1,nk+1,3),su(0:ni+1,nk+1,3),sv(0:ni+1,nk+1,3),sth(0:ni+1,nk+1,3),        &
            sthold(0:ni+1,nk+1,3),sqvold(0:ni+1,nk+1,3),srho(0:ni+1,nk+1,3),sp(0:ni+1,nk+1,3), &
            spi(0:ni+1,nk+1,3),sdz(0:ni+1,nk+1,3),sqv(0:ni+1,nk+1,3),sqc(0:ni+1,nk+1,3),        &
            sqr(0:ni+1,nk+1,3),sqi(0:ni+1,nk+1,3),sqs(0:ni+1,nk+1,3),sqg(0:ni+1,nk+1,3),        &
            sqnc(0:ni+1,nk+1,3),sqnr(0:ni+1,nk+1,3),sqni(0:ni+1,nk+1,3),sqns(0:ni+1,nk+1,3),    &
            sqng(0:ni+1,nk+1,3),sqna(0:ni+1,nk+1,3) )
  allocate( schem(0:ni+1,nk+1,3,nchem) , sradar(0:ni+1,nk+1,3,1) )
  allocate( sxland(0:ni+1,3),sxlat(0:ni+1,3),sxlon(0:ni+1,3),srainnc(0:ni+1,3),srainncv(0:ni+1,3), &
            ssnownc(0:ni+1,3),ssnowncv(0:ni+1,3),sgrpnc(0:ni+1,3),sgrpncv(0:ni+1,3),ssr(0:ni+1,3),  &
            sivg(0:ni+1,3) )
  sxlat = 0.0 ; sxlon = 0.0 ; sivg = 0 ; sradar = 0.0

  jloop:  DO jj=1,nj

    sw = 0.0 ; su = 0.0 ; sv = 0.0 ; sth = 0.0 ; sthold = 0.0 ; sqvold = 0.0 ; srho = 0.0
    sp = 0.0 ; spi = 0.0 ; sdz = 0.0 ; sqv = 0.0 ; sqc = 0.0 ; sqr = 0.0 ; sqi = 0.0
    sqs = 0.0 ; sqg = 0.0 ; sqnc = 0.0 ; sqnr = 0.0 ; sqni = 0.0 ; sqns = 0.0 ; sqng = 0.0
    sqna = 0.0 ; schem = 0.0
    srainnc = 0.0 ; srainncv = 0.0 ; ssnownc = 0.0 ; ssnowncv = 0.0 ; sgrpnc = 0.0
    sgrpncv = 0.0 ; ssr = 0.0

    do n=1,3
      j = jj-2+n
      do k=1,nk+1
      do i=0,ni+1
        ! levels 1..nk;  level nk+1 (WRF's staggered top) repeats nk
        sthold(i,k,n) = hth(i,j,min(k,nk))
        sqvold(i,k,n) = hqv(i,j,min(k,nk))
        sp(i,k,n)     = hp(i,j,min(k,nk))
        spi(i,k,n)    = hpi(i,j,min(k,nk))
        su(i,k,n)     = hu(i,j,min(k,nk))
        sv(i,k,n)     = hv(i,j,min(k,nk))
        ! theta, qv:  the scheme uses them at its own points, and on its
        ! first step sets th_old, qv_old = theta, qv at the neighbours too
        ! (then hth, hqv hold the current values);  the own row is set below
        sth(i,k,n)  = hth(i,j,min(k,nk))
        sqv(i,k,n)  = hqv(i,j,min(k,nk))
        ! density, layer depth:  used at the own points only
        srho(i,k,n) = rho(max(1,min(ni,i)),jj,min(k,nk))
        sdz(i,k,n)  = dz*rmh(max(1,min(ni,i)),jj,min(k,nk))
      enddo
      enddo
      do i=0,ni+1
        if( sbm_aerosol.eq.1 )then
          sxland(i,n) = 1.0
        elseif( sbm_aerosol.eq.2 )then
          sxland(i,n) = 2.0
        else
          sxland(i,n) = xland(max(1,min(ni,i)),jj)
        endif
      enddo
    enddo
    ! own row (n = 2):  w on its levels, moisture, bins
    do k=1,nk+1
    do i=1,ni
      sw(i,k,2) = w3d(i,jj,k)
    enddo
    enddo
    ! v on the north face of the row (n = 3 holds v(j+1))
    do k=1,nk
    do i=1,ni
      sth(i,k,2) = th0(i,jj,k)+th3d(i,jj,k)
      sqv(i,k,2) = q3d(i,jj,k,1)
      sqc(i,k,2) = q3d(i,jj,k,2)
      sqr(i,k,2) = q3d(i,jj,k,3)
      sqi(i,k,2) = q3d(i,jj,k,4)
      sqs(i,k,2) = q3d(i,jj,k,5)
      sqg(i,k,2) = q3d(i,jj,k,6)
    enddo
    enddo
    do n=2,nchem
    do k=1,nk
    do i=1,ni
      schem(i,k,2,n) = q3d(i,jj,k,n+qoff)
    enddo
    enddo
    enddo

    call fast_sbm( w=sw, u=su, v=sv, th_old=sthold,                         &
                   chem_new=schem, n_chem=nchem,                            &
                   itimestep=nstep, dt=dt, dx=dx, dy=dy,                    &
                   dz8w=sdz, rho_phy=srho, p_phy=sp, pi_phy=spi, th_phy=sth, &
                   xland=sxland, domain_id=1, ivgtyp=sivg, xlat=sxlat, xlong=sxlon, &
                   qv=sqv, qc=sqc, qr=sqr, qi=sqi, qs=sqs, qg=sqg, qv_old=sqvold,   &
                   qnc=sqnc, qnr=sqnr, qni=sqni, qns=sqns, qng=sqng, qna=sqna,      &
                   ids=1, ide=ni+1, jds=jj-1, jde=jj+2, kds=1, kde=nk+1,            &
                   ims=0, ime=ni+1, jms=jj-1, jme=jj+1, kms=1, kme=nk+1,            &
                   its=1, ite=ni,   jts=jj,   jte=jj,   kts=1, kte=nk,              &
                   sbmradar=sradar, num_sbmradar=1, sbm_diagnostics=0,              &
                   rainnc=srainnc, rainncv=srainncv, snownc=ssnownc, snowncv=ssnowncv, &
                   graupelnc=sgrpnc, graupelncv=sgrpncv, sr=ssr )

    do k=1,nk
    do i=1,ni
      th3d(i,jj,k)   = sth(i,k,2)-th0(i,jj,k)
      q3d(i,jj,k,1)  = sqv(i,k,2)
      q3d(i,jj,k,2)  = sqc(i,k,2)
      q3d(i,jj,k,3)  = sqr(i,k,2)
      q3d(i,jj,k,4)  = sqi(i,k,2)
      q3d(i,jj,k,5)  = sqs(i,k,2)
      q3d(i,jj,k,6)  = sqg(i,k,2)
      thonew(i,jj,k) = sthold(i,k,2)
      qvonew(i,jj,k) = sqvold(i,k,2)
      ! density with the new temperature and vapor (as for the other schemes)
      rho(i,jj,k) = prs(i,jj,k)/( rd*sth(i,k,2)*(pi0(i,jj,k)+pp3d(i,jj,k))*(1.0+q3d(i,jj,k,1)*reps) )
    enddo
    enddo
    do n=2,nchem
    do k=1,nk
    do i=1,ni
      q3d(i,jj,k,n+qoff) = schem(i,k,2,n)
    enddo
    enddo
    enddo
    do i=1,ni
      pmm = srainncv(i,2)                 ! mm in this step
      do n=1,nrain
        rain(i,jj,n) = rain(i,jj,n) + 0.1*pmm
      enddo
      prate(i,jj) = pmm/dt
      train = train + dble(pmm)*ruh(i)*rvh(jj)*dx*dy
    enddo

  ENDDO  jloop

  do k=1,nk
  do j=1,nj
  do i=1,ni
    fsbm_tho(i,j,k) = thonew(i,j,k)
    fsbm_qvo(i,j,k) = qvonew(i,j,k)
  enddo
  enddo
  enddo

  deallocate( hth,hqv,hp,hpi,hu,hv,thonew,qvonew )
  deallocate( sw,su,sv,sth,sthold,sqvold,srho,sp,spi,sdz,sqv,sqc,sqr,sqi,sqs,sqg,     &
              sqnc,sqnr,sqni,sqns,sqng,sqna,schem,sradar,sxland,sxlat,sxlon,srainnc,  &
              srainncv,ssnownc,ssnowncv,sgrpnc,sgrpncv,ssr,sivg )

  contains

    ! one halo point (and corners) of a scalar-shaped array
    subroutine xs(f)
    implicit none
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: f
    call prepcorners(f,nw1,nw2,ne1,ne2,sw1,sw2,se1,se2,  &
                       pw1,pw2,pe1,pe2,ps1,ps2,pn1,pn2,reqs_p,1)
    end subroutine xs

  end subroutine fsbm_driver

!-----------------------------------------------------------------------
!  radar reflectivity (dBZ) from the bins:  Rayleigh, Z = sum N D**6,
!  with the melted-equivalent diameter and the dielectric factor 0.224
!  for ice, snow and hail (graupel).  Bin k of a hydrometeor holds the
!  mass mixing ratio q_k of particles of mass x_k:  N_k = rho q_k / x_k.

  subroutine fsbm_dbz(rho,q3d,dbz)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,numq
  use module_mp_fast_sbm, only : XL,XS,XG,XH
  implicit none
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: rho
  real, intent(in), dimension(ib:ie,jb:je,kb:ke,numq) :: q3d
  real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dbz
  integer :: i,j,k,n
  double precision :: z,xg_(33),dmm(33,3)
  real, parameter :: pi = 3.14159265
  ! melted diameters (mm) of the bin masses (g)
  if( sbm_hail.eq.1 )then
    xg_ = XH(1:33)
  else
    xg_ = XG(1:33)
  endif
  do n=1,33
    dmm(n,1) = 10.0d0*( 6.0d0*XL(n)/pi )**(1.0d0/3.0d0)
    dmm(n,2) = 10.0d0*( 6.0d0*XS(n)/pi )**(1.0d0/3.0d0)
    dmm(n,3) = 10.0d0*( 6.0d0*xg_(n)/pi )**(1.0d0/3.0d0)
  enddo
  do k=1,nk
  do j=1,nj
  do i=1,ni
    z = 0.0d0
    do n=1,33
      ! N (m**-3) = rho (kg/m3) * q / (x (g) * 1e-3)
      z = z + rho(i,j,k)*max(0.0,q3d(i,j,k,sbm_ibin1+n-1))/(XL(n)*1.0d-3)*dmm(n,1)**6          &
            + 0.224d0*rho(i,j,k)*max(0.0,q3d(i,j,k,sbm_ibin1+32+n))/(XS(n)*1.0d-3)*dmm(n,2)**6 &
            + 0.224d0*rho(i,j,k)*max(0.0,q3d(i,j,k,sbm_ibin1+65+n))/(xg_(n)*1.0d-3)*dmm(n,3)**6
    enddo
    if( z.gt.1.0d-3 )then
      dbz(i,j,k) = 10.0*log10(z)
    else
      dbz(i,j,k) = -30.0
    endif
  enddo
  enddo
  enddo
  end subroutine fsbm_dbz

  end module fsbm_cm1
