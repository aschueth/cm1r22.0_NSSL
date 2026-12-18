#ifdef RRTMGP
  MODULE rad_rrtmgp_module

!-----------------------------------------------------------------------
!  CM1 interface to RTE+RRTMGP  (radopt = 3)
!
!  RTE+RRTMGP (Pincus, Mlawer, Delamere, 2019, JAMES) is the successor of
!  RRTMG.  Its OpenACC kernels run on GPUs; built without OpenACC it runs
!  on CPUs.  https://github.com/earth-system-radiation/rte-rrtmgp
!
!  Coupling to CM1 follows the RRTMG option (radopt=2):
!   - same inputs:  temperature/pressure at layers and levels (surface
!     level temperature = skin temperature), water vapor, cloud water, cloud
!     ice and snow (rain and graupel are not radiatively active), cloud
!     fraction from cal_cldfra1, effective radii from the microphysics
!     (or the RRTMG defaults), ozone climatology from INIRAD, CO2 as a
!     function of year, other gases as in RRTMG
!   - same outputs:  temperature tendencies (lwten, swten, and clear-sky
!     lwtenc, swtenc), TOA/surface fluxes, gsw, glw, olr, cloud forcing
!  Differences:
!   - clouds:  a cloudy layer (cldfra > 0) is treated as fully overcast
!     with the grid-mean water path (no McICA sub-column sampling); at
!     cloud-resolving resolution cal_cldfra1 gives 0 or 1 almost
!     everywhere
!   - ice + snow:  combined into one ice water path with a mass-weighted
!     effective radius (snow > 130 microns treated as in RRTMG: 130 microns
!     with the water path reduced by (130/re)**2); generalized effective
!     size = 1.5396 x effective radius (as RRTMG)
!   - above the model top:  nbuf layers up to ptoa (lowest 4 hPa thick, as
!     in RRTMG), temperatures from the US standard atmosphere shifted to match
!     the model-top temperature, water vapor = model-top value (as RRTMG)
!
!  Slant-path shortwave (slant_sw = 1):
!   The shortwave of each surface point is computed along the tilted column
!   that points at the sun ("tilted independent column approximation",
!   TICA; Varnai and Davies 1999, Wapler and Mayer 2008, Jakub and Mayer
!   2015):  the layer k of the column of surface point (i,j) is taken from
!   the grid point displaced toward the sun by h(k)*tan(zenith) (h = height
!   of the layer above the ground):  on a uniform grid, the displacement is
!   rounded to the nearest grid point;  in a stretched direction
!   (stretch_x/y=1), the grid cell that contains the displaced point is
!   used, so the shift in grid points varies across the domain.  The
!   heating rates of the tilted column are put back where they were taken
!   from, so cloud shadows fall on the surface away from the sun and the
!   sunlit sides of clouds are heated.  Surface fluxes belong to the surface
!   point of the column.  The sun direction is uniform (ctrlat, ctrlon) and
!   is recomputed every radiation step.  tan(zenith) is capped at tanmax.
!   Boundaries:  periodic directions wrap around, otherwise the edge values
!   are extended.  The longwave stays vertical.
!   Implementation:  index maps (global indices) for x and y, forward (to
!   the tilted columns) and backward (heating rates back);  with MPI, one
!   MPI_Alltoallv along each row / column of ranks.  On a stretched grid
!   the backward map is not the exact inverse of the forward map (a point
!   can be sampled by two columns, or by none), so the domain total of the
!   shortwave heating is not exactly conserved.
!
!  Data files (in the run directory):  rrtmgp-gas-lw-g128.nc,
!  rrtmgp-gas-sw-g112.nc, rrtmgp-clouds-lw-bnd.nc, rrtmgp-clouds-sw-bnd.nc
!  (from https://github.com/earth-system-radiation/rrtmgp-data)
!-----------------------------------------------------------------------

  use mo_rte_kind,            only : wp
  use mo_gas_concentrations,  only : ty_gas_concs
  use mo_gas_optics_rrtmgp,   only : ty_gas_optics_rrtmgp
  use mo_cloud_optics_rrtmgp, only : ty_cloud_optics_rrtmgp
  use mo_optical_props,       only : ty_optical_props_1scl, ty_optical_props_2str
  use mo_source_functions,    only : ty_source_func_lw
  use mo_fluxes,              only : ty_fluxes_broadband
  use mo_rte_lw,              only : rte_lw
  use mo_rte_sw,              only : rte_sw
  use mo_optics_utils_rrtmgp, only : load_gas_optics, load_cloud_optics

  implicit none

  private
  public :: rrtmgp_cm1_init, rrtmgp_cm1_run

  integer, parameter :: ngas = 12
  character(len=5), dimension(ngas), parameter :: gas_names =               &
      [character(len=5) :: 'h2o','co2','o3','n2o','co','ch4','o2','n2',    &
                           'ccl4','cfc11','cfc12','cfc22']

  integer,  parameter :: nbuf = 16       ! layers above the model top
  real(wp), parameter :: dpbuf = 400.0_wp ! thickness (Pa) of the lowest of them (as RRTMG's 4 hPa)
  real(wp), parameter :: ptoa = 2.0_wp   ! pressure (Pa) at top of atmosphere
  integer,  parameter :: ncb_max = 1024  ! columns per block (at most)

  ! molecular weight ratios (dry air / gas):  mass -> volume mixing ratio
  real(wp), parameter :: vmr_h2o = 28.9647_wp/18.01528_wp
  real(wp), parameter :: vmr_o3  = 28.9647_wp/47.9982_wp

  ! US standard atmosphere (1976):  pressure (Pa) and temperature (K)
  integer,  parameter :: nstd = 8
  real(wp), parameter, dimension(nstd) :: pstd =                            &
      [101325._wp, 22632._wp, 5474.9_wp, 868.02_wp, 110.91_wp, 66.939_wp,   &
       3.9564_wp, 0.3734_wp]
  real(wp), parameter, dimension(nstd) :: tstd =                            &
      [288.15_wp, 216.65_wp, 216.65_wp, 228.65_wp, 270.65_wp, 270.65_wp,    &
       214.65_wp, 186.87_wp]

  type(ty_gas_optics_rrtmgp),   save :: k_lw, k_sw
  type(ty_cloud_optics_rrtmgp), save :: c_lw, c_sw
  type(ty_gas_concs),           save :: gas
  type(ty_optical_props_1scl),  save :: atm_lw, cld_lw
  type(ty_optical_props_2str),  save :: atm_sw, cld_sw
  type(ty_source_func_lw),      save :: src_lw
  type(ty_fluxes_broadband),    save :: flx

  integer,  save :: ncb = 0, nlay = 0, nbl, nbs, ngs
  real(wp), save :: tmin, tmax
  real(wp), save :: rlmin, rlmax, dimin, dimax
  !$acc declare create(rlmin,rlmax,dimin,dimax)
  logical,  save :: inited = .false.

  ! slant-path shortwave
  integer,  parameter :: nfs = 8          ! fields moved to the slant columns
  real(wp), parameter :: tanmax = 10.0_wp ! max tan(zenith) (zenith 84.3 deg)
  integer,  save :: comm_row, comm_col    ! MPI:  ranks along x, along y
  ! index maps (global indices):  layer k of the tilted column of the point
  ! with global index g is taken from point mxf(g,k) (x), myf(g,k) (y);
  ! the heating rates go back with mxb, myb
  integer,  allocatable, save, dimension(:,:) :: mxf, mxb, myf, myb
  real(wp), allocatable, save, dimension(:) :: xfg, yfg   ! global cell faces (m)
  logical,  save :: havefaces = .false.
  real,     allocatable, save, dimension(:,:,:,:) :: fsl, ftmp
  ! with terrain (slant_fields_ter):  height (m) at which layer k of a
  ! tilted column samples the column (i,j), and the sigma of CM1's w levels
  real,     allocatable, save, dimension(:,:,:) :: ztg
  real,     allocatable, save, dimension(:) :: sgf

  real(wp), allocatable, target, save, dimension(:,:) ::                    &
      play, plev, tlay, tlev, h2o, o3v, lwp, iwp, rel, dei,                 &
      emis, albdir, albdif, toa,                                            &
      fu, fd, fuc, fdc, fdir, fdirc,                                        &
      su, sd, suc, sdc
  real(wp), allocatable, save, dimension(:) :: tsfc, mu0

  ! ozone climatology of the RRTMG option (O3DATA in module_ra_rrtmg_lw,
  ! annual mean of the summer/winter profiles, usecode=2):  mass mixing
  ! ratio o3tab(n) at pressures ptab(n) (hPa)
  real(wp), save, dimension(31) :: o3tab, ptab
  !$acc declare create(o3tab,ptab)

  CONTAINS

!-----------------------------------------------------------------------

  subroutine check(msg)
  character(len=*), intent(in) :: msg
  if( len_trim(msg).gt.0 )then
    print *,'  RRTMGP error: ',trim(msg)
    call stopcm1
  endif
  end subroutine check

!-----------------------------------------------------------------------
!  read coefficient files, set constant gas concentrations

  subroutine rrtmgp_cm1_init(myid,year)
  use input, only : nk,ni,nj,nx,ny,slant_sw,myi,myj,terrain_flag
#ifdef MPI
  use mpi
#endif
  implicit none
  integer, intent(in) :: myid,year
  real(wp) :: co2
  integer :: n,ierr

  if( inited ) return

  call check( gas%init(gas_names) )
  ! constant gases:  same values as the RRTMG option
  co2 = (280.0_wp + 90.0_wp*exp(0.02_wp*(year-2000)))*1.0e-6_wp
  call check( gas%set_vmr('co2',  co2) )
  call check( gas%set_vmr('ch4',  1774.e-9_wp) )
  call check( gas%set_vmr('n2o',  319.e-9_wp) )
  call check( gas%set_vmr('co',   0.0_wp) )
  call check( gas%set_vmr('o2',   0.209_wp) )
  call check( gas%set_vmr('n2',   0.781_wp) )
  call check( gas%set_vmr('ccl4', 0.093e-9_wp) )
  call check( gas%set_vmr('cfc11',0.251e-9_wp) )
  call check( gas%set_vmr('cfc12',0.538e-9_wp) )
  call check( gas%set_vmr('cfc22',0.169e-9_wp) )

  call load_gas_optics(k_lw, 'rrtmgp-gas-lw-g128.nc', gas)
  call load_gas_optics(k_sw, 'rrtmgp-gas-sw-g112.nc', gas)
  call load_cloud_optics(c_lw, 'rrtmgp-clouds-lw-bnd.nc')
  call load_cloud_optics(c_sw, 'rrtmgp-clouds-sw-bnd.nc')
  call check( c_lw%set_ice_roughness(2) )
  call check( c_sw%set_ice_roughness(2) )

  nbl = k_lw%get_nband()
  nbs = k_sw%get_nband()
  ngs = k_sw%get_ngpt()
  tmin = max(k_lw%get_temp_min(),k_sw%get_temp_min())
  tmax = min(k_lw%get_temp_max(),k_sw%get_temp_max())
  rlmin = c_lw%get_min_radius_liq()
  rlmax = c_lw%get_max_radius_liq()
  dimin = c_lw%get_min_diameter_ice()
  dimax = c_lw%get_max_diameter_ice()
#ifdef GPU_SEPMEM
      call acc_gpu_push()
#endif
  !$acc update device(rlmin,rlmax,dimin,dimax)
#ifdef GPU_SEPMEM
      call acc_gpu_pop()
#endif
  if( ptoa.lt.max(k_lw%get_press_min(),k_sw%get_press_min()) )then
    print *,'  RRTMGP: ptoa below table minimum pressure'
    call stopcm1
  endif

  nlay = nk + nbuf
  ncb  = min(ncb_max, ni*nj)
  allocate( play(ncb,nlay), plev(ncb,nlay+1), tlay(ncb,nlay), tlev(ncb,nlay+1), &
            h2o(ncb,nlay), o3v(ncb,nlay), lwp(ncb,nlay), iwp(ncb,nlay),          &
            rel(ncb,nlay), dei(ncb,nlay), emis(nbl,ncb), albdir(nbs,ncb),        &
            albdif(nbs,ncb), toa(ncb,ngs), tsfc(ncb), mu0(ncb),                  &
            fu(ncb,nlay+1), fd(ncb,nlay+1), fuc(ncb,nlay+1), fdc(ncb,nlay+1),    &
            su(ncb,nlay+1), sd(ncb,nlay+1), suc(ncb,nlay+1), sdc(ncb,nlay+1),    &
            fdir(ncb,nlay+1), fdirc(ncb,nlay+1) )
#ifdef GPU_SEPMEM
  ! work arrays:  filled and used on the GPU only (MEM=separate)
#ifdef GPU_SEPMEM
      call acc_gpu_push()
#endif
  !$acc enter data create(play,plev,tlay,tlev,h2o,o3v,lwp,iwp,rel,dei,emis,    &
  !$acc                   albdir,albdif,toa,tsfc,mu0,fu,fd,fuc,fdc,su,sd,suc,  &
  !$acc                   sdc,fdir,fdirc)
#ifdef GPU_SEPMEM
      call acc_gpu_pop()
#endif
#endif

  call check( atm_lw%alloc_1scl(ncb, nlay, k_lw) )
  call check( src_lw%alloc(ncb, nlay, k_lw) )
  call check( cld_lw%init(c_lw) )
  call check( cld_lw%alloc_1scl(ncb, nlay) )
  call check( atm_sw%alloc_2str(ncb, nlay, k_sw) )
  call check( cld_sw%init(c_sw) )
  call check( cld_sw%alloc_2str(ncb, nlay) )

  call ozone_table()

  if( slant_sw.eq.1 )then
    allocate( mxf(nx,nk), mxb(nx,nk), myf(ny,nk), myb(ny,nk),               &
              xfg(nx+1), yfg(ny+1), fsl(ni,nj,nk,nfs), ftmp(ni,nj,nk,nfs) )
    if( terrain_flag ) allocate( ztg(ni,nj,nk), sgf(nk+1) )
#ifdef GPU_SEPMEM
#ifdef GPU_SEPMEM
      call acc_gpu_push()
#endif
    !$acc enter data create(fsl,ftmp)
#ifdef GPU_SEPMEM
      call acc_gpu_pop()
#endif
#endif
#ifdef MPI
    ! communicators of the ranks in the same row (x) and column (y):
    ! rank in comm_row = myi-1, rank in comm_col = myj-1
    call MPI_Comm_split(MPI_COMM_WORLD,myj,myi,comm_row,ierr)
    call MPI_Comm_split(MPI_COMM_WORLD,myi,myj,comm_col,ierr)
#endif
  endif

  inited = .true.
  if( myid.eq.0 )then
    print *,'  RRTMGP initialized:  LW bands,gpts = ',nbl,k_lw%get_ngpt(),  &
            '  SW bands,gpts = ',nbs,ngs
    print *,'                       co2 (ppmv) = ',co2*1.0e6_wp,'  layers above model top = ',nbuf
    if( slant_sw.eq.1 ) print *,'                       slant-path shortwave (slant_sw=1)'
    if( slant_sw.eq.1 .and. terrain_flag )  &
      print *,'                       slant-path shortwave over terrain:  sampled at the heights of each column'
  endif

  end subroutine rrtmgp_cm1_init

!-----------------------------------------------------------------------
!  temperature (K) of the US standard atmosphere at pressure p (Pa)

  real(wp) function t_std(p)
  !$acc routine seq
  real(wp), intent(in) :: p
  integer :: n
  real(wp) :: f
  if( p.ge.pstd(1) )then
    t_std = tstd(1)
  elseif( p.le.pstd(nstd) )then
    t_std = tstd(nstd)
  else
    n = 1
    do while( p.lt.pstd(n+1) )
      n = n+1
    enddo
    f = log(p/pstd(n))/log(pstd(n+1)/pstd(n))
    t_std = tstd(n) + f*(tstd(n+1)-tstd(n))
  endif
  end function t_std

!-----------------------------------------------------------------------
!  levels above the model top, for one column:  p(0)=ptop ... p(nbuf)=ptoa,
!  p(m-1)-p(m) = dp1*r**(m-1), with dp1 = dpbuf (or smaller if the model
!  top is close to ptoa) and r > 1 such that the layers end at ptoa

  subroutine buffer_levels(ptop,pb)
  !$acc routine seq
  implicit none
  real(wp), intent(in) :: ptop
  real(wp), intent(out), dimension(0:nbuf) :: pb
  real(wp) :: dp1, tot, r, rlo, rhi, s
  integer :: m, it
  tot = ptop - ptoa
  dp1 = min(dpbuf, 0.5_wp*tot/nbuf)
  rlo = 1.0_wp
  rhi = 10.0_wp
  do it=1,60
    r = 0.5_wp*(rlo+rhi)
    s = dp1*(r**nbuf-1.0_wp)/(r-1.0_wp)
    if( s.gt.tot )then
      rhi = r
    else
      rlo = r
    endif
  enddo
  pb(0) = ptop
  s = 0.0_wp
  do m=1,nbuf-1
    s = s + dp1*r**(m-1)
    pb(m) = max(ptoa, ptop - s)
  enddo
  pb(nbuf) = ptoa
  end subroutine buffer_levels

!-----------------------------------------------------------------------
!  ozone table:  same numbers and averaging as O3DATA (module_ra_rrtmg_lw)

  subroutine ozone_table()
  implicit none
  real(wp), dimension(31) :: o3sum, ppsum, o3win, ppwin, o3ann
  integer :: k
  o3sum = [5.297E-8,5.852E-8,6.579E-8,7.505E-8,                     &
        8.577E-8,9.895E-8,1.175E-7,1.399E-7,1.677E-7,2.003E-7,      &
        2.571E-7,3.325E-7,4.438E-7,6.255E-7,8.168E-7,1.036E-6,      &
        1.366E-6,1.855E-6,2.514E-6,3.240E-6,4.033E-6,4.854E-6,      &
        5.517E-6,6.089E-6,6.689E-6,1.106E-5,1.462E-5,1.321E-5,      &
        9.856E-6,5.960E-6,5.960E-6]
  ppsum = [955.890,850.532,754.599,667.742,589.841,                 &
        519.421,455.480,398.085,347.171,301.735,261.310,225.360,    &
        193.419,165.490,141.032,120.125,102.689, 87.829, 75.123,    &
         64.306, 55.086, 47.209, 40.535, 34.795, 29.865, 19.122,    &
          9.277,  4.660,  2.421,  1.294,  0.647]
  o3win = [4.629E-8,4.686E-8,5.017E-8,5.613E-8,                     &
        6.871E-8,8.751E-8,1.138E-7,1.516E-7,2.161E-7,3.264E-7,      &
        4.968E-7,7.338E-7,1.017E-6,1.308E-6,1.625E-6,2.011E-6,      &
        2.516E-6,3.130E-6,3.840E-6,4.703E-6,5.486E-6,6.289E-6,      &
        6.993E-6,7.494E-6,8.197E-6,9.632E-6,1.113E-5,1.146E-5,      &
        9.389E-6,6.135E-6,6.135E-6]
  ppwin = [955.747,841.783,740.199,649.538,568.404,                 &
        495.815,431.069,373.464,322.354,277.190,237.635,203.433,    &
        174.070,148.949,127.408,108.915, 93.114, 79.551, 67.940,    &
         58.072, 49.593, 42.318, 36.138, 30.907, 26.362, 16.423,    &
          7.583,  3.620,  1.807,  0.938,  0.469]
  o3ann(1) = 0.5*(o3sum(1)+o3win(1))
  do k=2,31
    o3ann(k) = o3win(k-1)+(o3win(k)-o3win(k-1))/(ppwin(k)-ppwin(k-1))*(ppsum(k)-ppwin(k-1))
  enddo
  do k=2,31
    o3ann(k) = 0.5*(o3ann(k)+o3sum(k))
  enddo
  o3tab = o3ann
  ! interpolation pressures as in O3DATA (half levels; ptab(1)=1100 hPa)
  ptab(1) = 1100.
  do k=2,31
    ptab(k) = (ppsum(k)+ppsum(k-1))/2.
  enddo
#ifdef GPU_SEPMEM
      call acc_gpu_push()
#endif
  !$acc update device(o3tab,ptab)
#ifdef GPU_SEPMEM
      call acc_gpu_pop()
#endif
  end subroutine ozone_table

!-----------------------------------------------------------------------
!  ozone volume mixing ratio at pressure p (Pa), as O3DATA (usecode=2)

  real(wp) function o3vmr(p)
  !$acc routine seq
  implicit none
  real(wp), intent(in) :: p
  real(wp) :: ph, frac, o3
  integer :: kk
  ph = 0.01_wp*p
  if( ph.gt.ptab(1) )then
    frac = (ph-ptab(1))/(ptab(2)-ptab(1))
    o3 = o3tab(1) + (o3tab(2)-o3tab(1))*frac
  elseif( ph.lt.ptab(31) )then
    frac = (ph-ptab(31))/(ptab(31)-ptab(30))
    o3 = o3tab(31) + (o3tab(31)-o3tab(30))*frac
  else
    kk = 1
    do while( ptab(kk).gt.ph .and. kk.lt.31 )
      kk = kk+1
    enddo
    frac = (ph-ptab(kk-1))/(ptab(kk)-ptab(kk-1))
    o3 = o3tab(kk-1) + (o3tab(kk)-o3tab(kk-1))*frac
  endif
  o3vmr = vmr_o3*max(0.0_wp,o3)
  end function o3vmr

!-----------------------------------------------------------------------
!  cloud properties of one layer (RRTMG conventions):
!  dpg = layer mass (g/m2) per unit mixing ratio (kg/kg)

  subroutine cloud_props(dpg,cf,qc,qi,qs,ec,ei,es,hc,hi,hs,wliq,wice,rl,di)
  !$acc routine seq
  implicit none
  real(wp), intent(in) :: dpg
  real, intent(in) :: cf,qc,qi,qs,ec,ei,es
  integer, intent(in) :: hc,hi,hs
  real(wp), intent(out) :: wliq,wice,rl,di
  real(wp) :: wl,wi,ws,rei,res,re
  wliq = 0.0_wp
  wice = 0.0_wp
  rl = rlmin
  di = dimin
  if( cf.gt.0.0 )then
    wl = dpg*max(0.0,qc)
    wi = dpg*max(0.0,qi)
    ws = dpg*max(0.0,qs)
    wliq = wl
    if( hc.ne.0 )then
      rl = min(rlmax,max(rlmin,1.0e6_wp*ec))
    else
      rl = min(rlmax,max(rlmin,10.0_wp))
    endif
    rei = 10.0_wp
    if( hi.ne.0 ) rei = max(5.0_wp,1.0e6_wp*ei)
    res = 10.0_wp
    if( hs.ne.0 ) res = max(10.0_wp,1.0e6_wp*es)
    ! as RRTMG:  snow larger than 130 microns uses 130 microns and a
    ! reduced water path (mass ~ diameter**2)
    if( res.gt.130.0_wp )then
      ws = ws*(130.0_wp/res)**2
      res = 130.0_wp
    endif
    wice = wi+ws
    if( (wi+ws).gt.0.0_wp )then
      re = (wi+ws)/( wi/rei + ws/res )
    else
      re = rei
    endif
    ! generalized effective size (Fu 1996) from effective radius, as RRTMG
    di = min(dimax,max(dimin,1.5396_wp*re))
  endif
  end subroutine cloud_props

!-----------------------------------------------------------------------
!  slant-path shortwave:  displacement of each layer toward the sun, and
!  the index maps (computed on rank 0 and broadcast, so that all ranks use
!  the same values).  isday = .false. if the sun is down.

  subroutine slant_shifts(zf,coszen,xf,yf,isday)
  use input, only : ib,ie,jb,je,kb,ke,ibr,ier,jbr,jer,nk,nx,ny,dx,dy,ctrlat, &
                    rad_declin,rad_hrang,myid,maxz,stretch_x,stretch_y,wbc,sbc,  &
                    terrain_flag
  use constants, only : pi
#ifdef MPI
  use mpi
#endif
  implicit none
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
  real, intent(in), dimension(ibr:ier,jbr:jer) :: coszen
  real, intent(in), dimension(ib:ie+1) :: xf
  real, intent(in), dimension(jb:je+1) :: yf
  logical, intent(out) :: isday
  integer :: k,ierr
  integer, dimension(2*nk+1) :: ibuf
  real(wp), dimension(2*nk) :: dbuf
  real(wp) :: mu,lat,ex,ey,s,tanz,h,zs,zt1

  ibuf = 0
  dbuf = 0.0_wp
  ! (coszen is copied to the host in radiation_driver;  zf is on the GPU)
  !$acc update self(zf(1:1,1:1,1:nk+1)) if_present
  if( myid.eq.0 .and. terrain_flag )then
    ! sigma of the w levels (slant_fields_ter), from rank 0's first column
    do k=1,nk+1
      sgf(k) = (zf(1,1,k)-zf(1,1,1))*maxz/(zf(1,1,nk+1)-zf(1,1,1))
    enddo
  endif
  if( myid.eq.0 )then
    mu = coszen(1,1)
    if( mu.gt.0.0_wp )then
      ibuf(2*nk+1) = 1
      ! horizontal direction toward the sun (x = east, y = north) times
      ! sin(zenith), from declination, latitude and hour angle
      lat = ctrlat*pi/180.0_wp
      ex = -cos(rad_declin)*sin(rad_hrang)
      ey =  sin(rad_declin)*cos(lat) - cos(rad_declin)*sin(lat)*cos(rad_hrang)
      s = sqrt(ex*ex+ey*ey)
      tanz = min(tanmax, sqrt(max(0.0_wp,1.0_wp-mu*mu))/mu)
      if( s.gt.1.0e-6_wp )then
        ex = tanz*ex/s
        ey = tanz*ey/s
        ! heights above ground (terrain-following coordinate:  nominal heights)
        zs  = zf(1,1,1)
        zt1 = zf(1,1,nk+1)
        do k=1,nk
          h = (0.5_wp*(zf(1,1,k)+zf(1,1,k+1))-zs)*maxz/(zt1-zs)
          ! uniform grid:  shift in grid points;  stretched:  displacement (m)
          if( stretch_x.eq.0 ) ibuf(k)    = nint(h*ex/dx)
          if( stretch_y.eq.0 ) ibuf(nk+k) = nint(h*ey/dy)
          dbuf(k)    = h*ex
          dbuf(nk+k) = h*ey
        enddo
      else
        ex = 0.0_wp
        ey = 0.0_wp
      endif
      if( stretch_x.eq.0 .and. stretch_y.eq.0 )then
        print 101,acos(mu)*180.0_wp/pi,                                      &
                  mod(atan2(ex,ey)*180.0_wp/pi+360.0_wp,360.0_wp),ibuf(nk),ibuf(2*nk)
      else
        print 102,acos(mu)*180.0_wp/pi,                                      &
                  mod(atan2(ex,ey)*180.0_wp/pi+360.0_wp,360.0_wp),           &
                  dbuf(nk)*0.001_wp,dbuf(2*nk)*0.001_wp
      endif
101   format('   slant SW:  zenith =',f6.2,'   azimuth =',f7.2,              &
             '   shift of top layer (x,y grid points) =',2i6)
102   format('   slant SW:  zenith =',f6.2,'   azimuth =',f7.2,              &
             '   shift of top layer (x,y km) =',2f9.2)
    endif
  endif
#ifdef MPI
  call MPI_BCAST(ibuf,2*nk+1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  if( terrain_flag ) call MPI_BCAST(sgf,nk+1,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  if( stretch_x.ne.0 .or. stretch_y.ne.0 )  &
  call MPI_BCAST(dbuf,2*nk,mpi_wp(),0,MPI_COMM_WORLD,ierr)
#endif
  isday = ( ibuf(2*nk+1).eq.1 )

  if( isday )then
    if( (stretch_x.ne.0 .or. stretch_y.ne.0) .and. .not.havefaces )  &
      call slant_faces(xf,yf)
    call slant_map(mxf,mxb,nx,ibuf(1:nk),dbuf(1:nk),xfg,stretch_x.ne.0,wbc.eq.1)
    call slant_map(myf,myb,ny,ibuf(nk+1:2*nk),dbuf(nk+1:2*nk),yfg,stretch_y.ne.0,sbc.eq.1)
  endif

  end subroutine slant_shifts

!-----------------------------------------------------------------------
!  global cell faces xfg(1:nx+1), yfg(1:ny+1) (m), from the faces of each rank

  subroutine slant_faces(xf,yf)
  use input, only : ib,ie,jb,je,ni,nj,nx,ny
#ifdef MPI
  use mpi
#endif
  implicit none
  real, intent(in), dimension(ib:ie+1) :: xf
  real, intent(in), dimension(jb:je+1) :: yf
#ifdef MPI
  integer :: ierr
  real(wp) :: e
  real(wp), dimension(ni) :: bx
  real(wp), dimension(nj) :: by

  ! ranks of comm_row (comm_col) are in order of myi (myj)
  bx(1:ni) = xf(1:ni)
  call MPI_Allgather(bx,ni,mpi_wp(),xfg,ni,mpi_wp(),comm_row,ierr)
  e = xf(ni+1)
  call MPI_Allreduce(e,xfg(nx+1),1,mpi_wp(),MPI_MAX,comm_row,ierr)
  by(1:nj) = yf(1:nj)
  call MPI_Allgather(by,nj,mpi_wp(),yfg,nj,mpi_wp(),comm_col,ierr)
  e = yf(nj+1)
  call MPI_Allreduce(e,yfg(ny+1),1,mpi_wp(),MPI_MAX,comm_col,ierr)
#else
  xfg(1:nx+1) = xf(1:ni+1)
  yfg(1:ny+1) = yf(1:nj+1)
#endif
  havefaces = .true.

  end subroutine slant_faces

#ifdef MPI
!-----------------------------------------------------------------------
!  MPI datatype of real(wp)

  integer function mpi_wp()
  use mpi
  implicit none
  if( wp.eq.kind(1.0d0) )then
    mpi_wp = MPI_DOUBLE_PRECISION
  else
    mpi_wp = MPI_REAL
  endif
  end function mpi_wp
#endif

!-----------------------------------------------------------------------
!  index maps along one direction (ng points):  forward mf (layer k of the
!  tilted column of point g comes from mf(g,k)) and backward mb (the heating
!  rate at point g comes from the column of point mb(g,k)).
!  Uniform grid:  shift sh(k) grid points.  Stretched grid (str):  the cell
!  (faces fg) that contains the cell center displaced by +-d(k) meters.

  subroutine slant_map(mf,mb,ng,sh,d,fg,str,per)
  use input, only : nk
  implicit none
  integer, intent(in) :: ng
  integer, intent(out), dimension(ng,nk) :: mf,mb
  integer, intent(in), dimension(nk) :: sh
  real(wp), intent(in), dimension(nk) :: d
  real(wp), intent(in), dimension(ng+1) :: fg
  logical, intent(in) :: str,per
  integer :: g,k
  real(wp) :: xc

  do k=1,nk
  do g=1,ng
    if( str )then
      xc = 0.5_wp*(fg(g)+fg(g+1))
      mf(g,k) = cell_at(xc+d(k),ng,fg,per)
      mb(g,k) = cell_at(xc-d(k),ng,fg,per)
    else
      mf(g,k) = src_index(g+sh(k),ng,per)
      mb(g,k) = src_index(g-sh(k),ng,per)
    endif
  enddo
  enddo

  end subroutine slant_map

!-----------------------------------------------------------------------
!  index of the cell (faces fg(1:ng+1)) that contains position x:
!  periodic, or clamped at the edges

  integer function cell_at(x0,ng,fg,per)
  implicit none
  real(wp), intent(in) :: x0
  integer, intent(in) :: ng
  real(wp), intent(in), dimension(ng+1) :: fg
  logical, intent(in) :: per
  real(wp) :: x
  integer :: lo,hi,m

  x = x0
  if( per ) x = fg(1) + modulo(x-fg(1),fg(ng+1)-fg(1))
  if( x.lt.fg(2) )then
    cell_at = 1
  elseif( x.ge.fg(ng) )then
    cell_at = ng
  else
    ! fg(lo) <= x < fg(hi)
    lo = 2
    hi = ng
    do while( hi-lo.gt.1 )
      m = (lo+hi)/2
      if( x.ge.fg(m) )then
        lo = m
      else
        hi = m
      endif
    enddo
    cell_at = lo
  endif

  end function cell_at

!-----------------------------------------------------------------------
!  slant-path shortwave:  fields of the tilted columns
!  fsl(i,j,k,n) = field n at layer k of the tilted column of surface point (i,j)
!   n = 1:  layer thickness (Pa)       5:  liquid water path (g/m2)
!       2:  p(bottom level)-p(layer)   6:  ice water path (g/m2)
!       3:  temperature (K)            7:  liquid effective radius (micron)
!       4:  h2o volume mixing ratio    8:  ice generalized eff. size (micron)

  subroutine slant_fields(prs,p8w,t3d,qv,qc,qi,qs,cldfra,effc,effi,effs,  &
                          has_reqc,has_reqi,has_reqs)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,ibr,ier,jbr,jer,kbr,ker
  use constants, only : g
  implicit none
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: prs,p8w,t3d,qv,qc,qi,qs
  real, intent(in), dimension(ibr:ier,jbr:jer,kbr:ker) :: cldfra,effc,effi,effs
  integer, intent(in) :: has_reqc,has_reqi,has_reqs
  integer :: i,j,k
  real(wp) :: dpg,wl,wi,rl,di

  !$ACC parallel loop gang vector collapse(3) private(dpg,wl,wi,rl,di)
  do k=1,nk
  do j=1,nj
  do i=1,ni
    fsl(i,j,k,1) = p8w(i,j,k)-p8w(i,j,k+1)
    fsl(i,j,k,2) = p8w(i,j,k)-prs(i,j,k)
    fsl(i,j,k,3) = t3d(i,j,k)
    fsl(i,j,k,4) = vmr_h2o*max(1.0e-12,qv(i,j,k))
    dpg = (real(p8w(i,j,k),wp)-real(p8w(i,j,k+1),wp))/g*1000.0_wp
    call cloud_props(dpg,cldfra(i,j,k),qc(i,j,k),qi(i,j,k),qs(i,j,k),        &
                     effc(i,j,k),effi(i,j,k),effs(i,j,k),                    &
                     has_reqc,has_reqi,has_reqs,wl,wi,rl,di)
    fsl(i,j,k,5) = wl
    fsl(i,j,k,6) = wi
    fsl(i,j,k,7) = rl
    fsl(i,j,k,8) = di
  enddo
  enddo
  enddo

  ! move to the tilted columns:  x, then y
  call shift_dir(fsl,ftmp,nfs,1,mxf)
  call shift_dir(ftmp,fsl,nfs,2,myf)

  end subroutine slant_fields

!-----------------------------------------------------------------------
!  slant-path shortwave over terrain (terrain_flag):  layer k of the
!  tilted column of surface point P is the air at P's own layer-k height
!  (zP + sigma_k*(maxz-zP)/maxz, zP = P's ground), at the point Q the ray
!  reaches (displaced by the same nominal height sigma_k*tan(zenith) as
!  without terrain).  The tilted column keeps P's own pressures (its layer
!  masses);  it takes from Q, at that height, the temperature and water
!  vapor (linear in height) and the cloud properties (nearest level;
!  water paths per unit layer mass, times P's layer mass in
!  rrtmgp_cm1_run).  A height below Q's ground (the ray inside the
!  terrain) takes Q's lowest level.  Steps:  (1) P's ground height for
!  each (Q,k) with the backward maps, (2) each Q samples its column at
!  those heights (ztg), (3) the forward shifts.
!  fsl(i,j,k,n) after the shifts:  n = 3 temperature, 4 h2o vmr,
!  5, 6 liquid, ice water path per (g/m2 per kg/kg), 7, 8 sizes.

  subroutine slant_fields_ter(zf,t3d,qv,qc,qi,qs,cldfra,effc,effi,effs,  &
                              has_reqc,has_reqi,has_reqs)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,ibr,ier,jbr,jer,kbr,ker,maxz
  implicit none
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: t3d,qv,qc,qi,qs
  real, intent(in), dimension(ibr:ier,jbr:jer,kbr:ker) :: cldfra,effc,effi,effs
  integer, intent(in) :: has_reqc,has_reqi,has_reqs
  integer :: i,j,k,kk,kn,lo,hi,m
  real :: zp,zm,w,tt,qq
  real, dimension(nk) :: zq
  real(wp) :: wl,wi,rl,di

#ifdef _OPENACC
  print *,'  slant_sw=1 with terrain is not available in the GPU build'
  call stopcm1
#endif

  ! (1) the ground height of the surface point whose layer k comes from (i,j)
  do k=1,nk
  do j=1,nj
  do i=1,ni
    ftmp(i,j,k,1) = zf(i,j,1)
  enddo
  enddo
  enddo
  call shift_dir(ftmp,fsl,1,2,myb)
  call shift_dir(fsl,ftmp,1,1,mxb)

  ! (2) sample each column at those heights
  do j=1,nj
  do i=1,ni
    do k=1,nk
      zq(k) = 0.5*(zf(i,j,k)+zf(i,j,k+1))
    enddo
    do k=1,nk
      zp = ftmp(i,j,k,1)
      zm = zp + 0.5*(sgf(k)+sgf(k+1))*(maxz-zp)/maxz
      ztg(i,j,k) = zm
      if( zm.le.zq(1) )then
        kk = 1
        w = 0.0
      elseif( zm.ge.zq(nk) )then
        kk = nk-1
        w = 1.0
      else
        ! zq(lo) <= zm < zq(hi)
        lo = 1
        hi = nk
        do while( hi-lo.gt.1 )
          m = (lo+hi)/2
          if( zm.ge.zq(m) )then
            lo = m
          else
            hi = m
          endif
        enddo
        kk = lo
        w = (zm-zq(lo))/(zq(hi)-zq(lo))
      endif
      kn = kk
      if( w.ge.0.5 ) kn = kk+1
      tt = (1.0-w)*t3d(i,j,kk)+w*t3d(i,j,kk+1)
      qq = (1.0-w)*qv(i,j,kk)+w*qv(i,j,kk+1)
      call cloud_props(1.0_wp,cldfra(i,j,kn),qc(i,j,kn),qi(i,j,kn),qs(i,j,kn),  &
                       effc(i,j,kn),effi(i,j,kn),effs(i,j,kn),                  &
                       has_reqc,has_reqi,has_reqs,wl,wi,rl,di)
      fsl(i,j,k,1) = 0.0
      fsl(i,j,k,2) = 0.0
      fsl(i,j,k,3) = tt
      fsl(i,j,k,4) = vmr_h2o*max(1.0e-12,qq)
      fsl(i,j,k,5) = wl
      fsl(i,j,k,6) = wi
      fsl(i,j,k,7) = rl
      fsl(i,j,k,8) = di
    enddo
  enddo
  enddo

  ! (3) move to the tilted columns:  x, then y
  call shift_dir(fsl,ftmp,nfs,1,mxf)
  call shift_dir(ftmp,fsl,nfs,2,myf)

  end subroutine slant_fields_ter

!-----------------------------------------------------------------------
!  slant-path shortwave over terrain:  the heating rates moved back to the
!  column (i,j) belong to the heights ztg(i,j,k) (not CM1's levels of the
!  column);  interpolate them (linear in height, end values held) to the
!  column's own levels.  Heights below the ground (rays inside the
!  terrain) are left out.

  subroutine slant_back_ter(zf,a)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk
  implicit none
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
  real, intent(inout), dimension(ni,nj,nk,nfs) :: a
  integer :: i,j,k,n,l,m
  real :: zz(nk),h1(nk),h2(nk),zk,w,t1,t2,t3
  do j=1,nj
  do i=1,ni
    n = 0
    do k=1,nk
      if( ztg(i,j,k).ge.zf(i,j,1) )then
        ! insertion, sorted by height
        m = n+1
        do while( m.gt.1 )
          if( zz(m-1).le.ztg(i,j,k) ) exit
          zz(m) = zz(m-1)
          h1(m) = h1(m-1)
          h2(m) = h2(m-1)
          m = m-1
        enddo
        zz(m) = ztg(i,j,k)
        h1(m) = a(i,j,k,1)
        h2(m) = a(i,j,k,2)
        n = n+1
      endif
    enddo
    do k=1,nk
      zk = 0.5*(zf(i,j,k)+zf(i,j,k+1))
      if( n.eq.0 )then
        t1 = 0.0
        t2 = 0.0
      elseif( zk.le.zz(1) )then
        t1 = h1(1)
        t2 = h2(1)
      elseif( zk.ge.zz(n) )then
        t1 = h1(n)
        t2 = h2(n)
      else
        l = 1
        do while( zz(l+1).lt.zk )
          l = l+1
        enddo
        t3 = zz(l+1)-zz(l)
        if( t3.gt.0.0 )then
          w = (zk-zz(l))/t3
        else
          w = 0.0
        endif
        t1 = (1.0-w)*h1(l)+w*h1(l+1)
        t2 = (1.0-w)*h2(l)+w*h2(l+1)
      endif
      a(i,j,k,1) = t1
      a(i,j,k,2) = t2
    enddo
  enddo
  enddo
  end subroutine slant_back_ter

!-----------------------------------------------------------------------
!  global index of the source point:  periodic, or clamped at the edges

  integer function src_index(gi,ng,per)
  implicit none
  integer, intent(in) :: gi,ng
  logical, intent(in) :: per
  if( per )then
    src_index = modulo(gi-1,ng)+1
  else
    src_index = min(ng,max(1,gi))
  endif
  end function src_index

!-----------------------------------------------------------------------
!  b(i,j,k,n) = a(map(i,k),j,k,n)  (dir=1)  or  a(i,map(j,k),k,n)  (dir=2),
!  map in global indices (MPI:  data from other ranks)

  subroutine shift_dir(a,b,nf,dir,map)
  use input, only : ni,nj,nk,nodex,nodey
  implicit none
  integer, intent(in) :: nf,dir
  real, intent(in),    dimension(ni,nj,nk,nf) :: a
  real, intent(inout), dimension(ni,nj,nk,nf) :: b
  integer, intent(in), dimension(:,:) :: map
  integer :: i,j,k,n,np

  if( dir.eq.1 )then
    np = nodex
  else
    np = nodey
  endif

#ifdef MPI
  if( np.gt.1 )then
    call shift_mpi(a,b,nf,dir,map)
    return
  endif
#endif

  if( dir.eq.1 )then
    !$ACC parallel loop gang vector collapse(4) copyin(map)
    do n=1,nf
    do k=1,nk
    do j=1,nj
    do i=1,ni
      b(i,j,k,n) = a(map(i,k),j,k,n)
    enddo
    enddo
    enddo
    enddo
  else
    !$ACC parallel loop gang vector collapse(4) copyin(map)
    do n=1,nf
    do k=1,nk
    do j=1,nj
    do i=1,ni
      b(i,j,k,n) = a(i,map(j,k),k,n)
    enddo
    enddo
    enddo
    enddo
  endif

  end subroutine shift_dir

!-----------------------------------------------------------------------
!  shift_dir with several ranks along the direction:  one MPI_Alltoallv
!  among the ranks of the row (dir=1) or column (dir=2).  Each rank sends,
!  level by level, the lines (all j for dir=1, all i for dir=2) that the
!  other ranks need.  Message order:  level k, then destination point l.

#ifdef MPI
  subroutine shift_mpi(a,b,nf,dir,map)
  use input, only : ni,nj,nk,nx,ny,nodex,nodey,myi,myj
  use mpi
  implicit none
  integer, intent(in) :: nf,dir
  real, intent(in),    dimension(ni,nj,nk,nf) :: a
  real, intent(inout), dimension(ni,nj,nk,nf) :: b
  integer, intent(in), dimension(:,:) :: map
  integer :: comm,np,me,nl,ng,nc,blk,k,l,n,c,e,r,s,gs,ns,ierr
  integer, allocatable, dimension(:) :: scnt,sdsp,rcnt,rdsp,pos,sk,sl
  integer, allocatable, dimension(:,:) :: roff
  real, allocatable, dimension(:) :: sbuf,rbuf

  if( dir.eq.1 )then
    comm = comm_row
    np = nodex
    me = myi-1
    nl = ni
    ng = nx
    nc = nj
  else
    comm = comm_col
    np = nodey
    me = myj-1
    nl = nj
    ng = ny
    nc = ni
  endif
  blk = nc*nf
  allocate( scnt(0:np-1), sdsp(0:np-1), rcnt(0:np-1), rdsp(0:np-1),         &
            pos(0:np-1), roff(nl,nk) )

  ! receive:  point l of level k comes from rank s;  roff = offset in rbuf
  rcnt = 0
  do k=1,nk
  do l=1,nl
    gs = map(me*nl+l,k)
    s = (gs-1)/nl
    roff(l,k) = s
    rcnt(s) = rcnt(s)+blk
  enddo
  enddo
  rdsp(0) = 0
  do s=1,np-1
    rdsp(s) = rdsp(s-1)+rcnt(s-1)
  enddo
  pos = rdsp
  do k=1,nk
  do l=1,nl
    s = roff(l,k)
    roff(l,k) = pos(s)
    pos(s) = pos(s)+blk
  enddo
  enddo

  ! send:  points of rank r whose source is on this rank (in rank r's order)
  ns = 0
  do r=0,np-1
  do k=1,nk
  do l=1,nl
    gs = map(r*nl+l,k)
    if( (gs-1)/nl.eq.me ) ns = ns+1
  enddo
  enddo
  enddo
  allocate( sk(max(1,ns)), sl(max(1,ns)), sbuf(max(1,ns*blk)), rbuf(nl*nk*blk) )
  ns = 0
  scnt = 0
  do r=0,np-1
  do k=1,nk
  do l=1,nl
    gs = map(r*nl+l,k)
    if( (gs-1)/nl.eq.me )then
      ns = ns+1
      sk(ns) = k
      sl(ns) = gs-me*nl
      scnt(r) = scnt(r)+blk
    endif
  enddo
  enddo
  enddo
  sdsp(0) = 0
  do r=1,np-1
    sdsp(r) = sdsp(r-1)+scnt(r-1)
  enddo

  if( dir.eq.1 )then
    !$ACC parallel loop gang vector collapse(3) copyin(sk,sl)
    do e=1,ns
    do n=1,nf
    do c=1,nc
      sbuf((e-1)*blk+(n-1)*nc+c) = a(sl(e),c,sk(e),n)
    enddo
    enddo
    enddo
  else
    !$ACC parallel loop gang vector collapse(3) copyin(sk,sl)
    do e=1,ns
    do n=1,nf
    do c=1,nc
      sbuf((e-1)*blk+(n-1)*nc+c) = a(c,sl(e),sk(e),n)
    enddo
    enddo
    enddo
  endif

  call MPI_Alltoallv(sbuf,scnt,sdsp,MPI_REAL,rbuf,rcnt,rdsp,MPI_REAL,comm,ierr)

  if( dir.eq.1 )then
    !$ACC parallel loop gang vector collapse(4) copyin(roff)
    do n=1,nf
    do k=1,nk
    do c=1,nc
    do l=1,nl
      b(l,c,k,n) = rbuf(roff(l,k)+(n-1)*nc+c)
    enddo
    enddo
    enddo
    enddo
  else
    !$ACC parallel loop gang vector collapse(4) copyin(roff)
    do n=1,nf
    do k=1,nk
    do l=1,nl
    do c=1,nc
      b(c,l,k,n) = rbuf(roff(l,k)+(n-1)*nc+c)
    enddo
    enddo
    enddo
    enddo
  endif

  deallocate( scnt, sdsp, rcnt, rdsp, pos, roff, sk, sl, sbuf, rbuf )

  end subroutine shift_mpi
#endif

!-----------------------------------------------------------------------

  subroutine rrtmgp_cm1_run(zf,xf,yf,prs,p8w,t3d,t8w,tsk,qv,qc,qi,qs,cldfra,      &
                 effc,effi,effs,has_reqc,has_reqi,has_reqs,emiss,albd,      &
                 coszen,solcon,o30,                                          &
                 lwten,swten,lwtenc,swtenc,                                  &
                 lwupt,lwuptc,lwdnt,lwdntc,lwupb,lwupbc,lwdnb,lwdnbc,        &
                 swupt,swuptc,swdnt,swdntc,swupb,swupbc,swdnb,swdnbc,        &
                 lwcf,swcf,glw,gsw,olr,coszr,swddir,swddni,swddif)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,ibr,ier,jbr,jer,kbr,ker,      &
                    ibl,iel,jbl,jel,slant_sw,terrain_flag
  use constants, only : g,cp
  implicit none

  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
  real, intent(in), dimension(ib:ie+1) :: xf
  real, intent(in), dimension(jb:je+1) :: yf
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: prs,p8w,t3d,t8w,qv,qc,qi,qs
  real, intent(in), dimension(ib:ie,jb:je) :: tsk
  real, intent(in), dimension(ibr:ier,jbr:jer,kbr:ker) :: cldfra,effc,effi,effs
  integer, intent(in) :: has_reqc,has_reqi,has_reqs
  real, intent(in), dimension(ibl:iel,jbl:jel) :: emiss,albd
  real, intent(in), dimension(ibr:ier,jbr:jer) :: coszen
  real, intent(in) :: solcon
  real, intent(inout), dimension(ibr:ier,jbr:jer,kbr:ker) :: o30,lwten,swten,lwtenc,swtenc
  real, intent(inout), dimension(ibr:ier,jbr:jer) :: lwupt,lwuptc,lwdnt,lwdntc,lwupb,lwupbc,lwdnb,lwdnbc
  real, intent(inout), dimension(ibr:ier,jbr:jer) :: swupt,swuptc,swdnt,swdntc,swupb,swupbc,swdnb,swdnbc
  real, intent(inout), dimension(ibr:ier,jbr:jer) :: lwcf,swcf,coszr,swddir,swddni,swddif
  real, intent(inout), dimension(ibl:iel,jbl:jel) :: glw,gsw
  real, intent(inout), dimension(ni,nj) :: olr

  integer :: ntot,c0,icb,c,i,j,k,m,ngpt,nday,kt
  real(wp) :: ptop,tofs,dp,tsum,qtop,gocp
  real(wp), dimension(0:nbuf) :: pb
  logical :: slant

  ntot = ni*nj
  kt = nk+1          ! model-top level
  gocp = g/cp

  !------------------------------------------
  !  slant-path shortwave:  fields of the tilted columns (daytime only)

  slant = .false.
  if( slant_sw.eq.1 )then
    call slant_shifts(zf,coszen,xf,yf,slant)
    if( slant )then
      if( terrain_flag )then
        call slant_fields_ter(zf,t3d,qv,qc,qi,qs,cldfra,effc,effi,effs,  &
                              has_reqc,has_reqi,has_reqs)
      else
        call slant_fields(prs,p8w,t3d,qv,qc,qi,qs,cldfra,effc,effi,effs,  &
                          has_reqc,has_reqi,has_reqs)
      endif
    endif
  endif

  !------------------------------------------
  !  loop over blocks of columns

  blocks:  &
  do c0 = 1,ntot,ncb

    !------------------------------------------
    ! fill column arrays (columns beyond ntot repeat the last column)

    nday = 0
    !$ACC parallel loop gang vector private(c,i,j,k,m,ptop,tofs,dp,qtop,pb) &
    !$ACC reduction(+:nday)
    do icb=1,ncb
      c = min(c0+icb-1,ntot)
      j = (c-1)/ni + 1
      i = c - (j-1)*ni
      do k=1,nk
        play(icb,k) = prs(i,j,k)
        tlay(icb,k) = min(tmax,max(tmin,real(t3d(i,j,k),wp)))
        h2o(icb,k)  = vmr_h2o*max(1.0e-12,qv(i,j,k))
      enddo
      do k=1,nk+1
        plev(icb,k) = p8w(i,j,k)
        tlev(icb,k) = min(tmax,max(tmin,real(t8w(i,j,k),wp)))
      enddo
      ! layers above the model top
      ptop = plev(icb,kt)
      tofs = tlev(icb,kt) - t_std(ptop)
      qtop = h2o(icb,nk)        ! as RRTMG:  water vapor above the model top = top value
      call buffer_levels(ptop,pb)
      do m=1,nbuf
        plev(icb,kt+m) = pb(m)
        play(icb,nk+m) = sqrt(plev(icb,kt+m-1)*plev(icb,kt+m))
        tlev(icb,kt+m) = min(tmax,max(tmin,t_std(plev(icb,kt+m))+tofs*plev(icb,kt+m)/ptop))
        tlay(icb,nk+m) = min(tmax,max(tmin,t_std(play(icb,nk+m))+tofs*play(icb,nk+m)/ptop))
        h2o(icb,nk+m)  = qtop
      enddo
      do k=1,nlay
        o3v(icb,k) = o3vmr(play(icb,k))
      enddo
      tsfc(icb) = min(tmax,max(tmin,real(tsk(i,j),wp)))
      ! clouds
      do k=nk+1,nlay
        lwp(icb,k) = 0.0_wp
        iwp(icb,k) = 0.0_wp
        rel(icb,k) = rlmin
        dei(icb,k) = dimin
      enddo
      do k=1,nk
        dp = (plev(icb,k)-plev(icb,k+1))/g*1000.0_wp     ! g/m2 per (kg/kg)
        call cloud_props(dp,cldfra(i,j,k),qc(i,j,k),qi(i,j,k),qs(i,j,k),     &
                         effc(i,j,k),effi(i,j,k),effs(i,j,k),                &
                         has_reqc,has_reqi,has_reqs,                         &
                         lwp(icb,k),iwp(icb,k),rel(icb,k),dei(icb,k))
      enddo
      ! surface
      do m=1,nbl
        emis(m,icb) = emiss(i,j)
      enddo
      do m=1,nbs
        albdir(m,icb) = albd(i,j)
        albdif(m,icb) = albd(i,j)
      enddo
      if( coszen(i,j).gt.0.0 )then
        mu0(icb) = coszen(i,j)
        if( c0+icb-1.le.ntot ) nday = nday+1
      else
        mu0(icb) = 1.0_wp
      endif
    enddo

    call check( gas%set_vmr('h2o', h2o) )
    call check( gas%set_vmr('o3',  o3v) )

    !------------------------------------------
    ! longwave:  clear sky, then all sky

    call check( k_lw%gas_optics(play, plev, tlay, tsfc, gas, atm_lw, src_lw, tlev=tlev) )
    flx%flux_up => fuc
    flx%flux_dn => fdc
    call check( rte_lw(atm_lw, src_lw, emis, flx) )
    call check( c_lw%cloud_optics(lwp, iwp, rel, dei, cld_lw) )
    call check( cld_lw%increment(atm_lw) )
    flx%flux_up => fu
    flx%flux_dn => fd
    call check( rte_lw(atm_lw, src_lw, emis, flx) )

    ! longwave heating rates (temperature tendencies, K/s) and fluxes
    !$ACC parallel loop gang vector private(c,i,j,k,dp)
    do icb=1,ncb
      c = c0+icb-1
      if( c.le.ntot )then
        j = (c-1)/ni + 1
        i = c - (j-1)*ni
        do k=1,nk
          dp = gocp/(plev(icb,k)-plev(icb,k+1))
          lwten(i,j,k)  = dp*( (fd(icb,k+1)-fu(icb,k+1)) - (fd(icb,k)-fu(icb,k)) )
          lwtenc(i,j,k) = dp*( (fdc(icb,k+1)-fuc(icb,k+1)) - (fdc(icb,k)-fuc(icb,k)) )
          o30(i,j,k)    = o3v(icb,k)
        enddo
        lwupt(i,j)  = fu(icb,nlay+1)
        lwuptc(i,j) = fuc(icb,nlay+1)
        lwdnt(i,j)  = fd(icb,nlay+1)
        lwdntc(i,j) = fdc(icb,nlay+1)
        lwupb(i,j)  = fu(icb,1)
        lwupbc(i,j) = fuc(icb,1)
        lwdnb(i,j)  = fd(icb,1)
        lwdnbc(i,j) = fdc(icb,1)
        lwcf(i,j) = lwuptc(i,j) - lwupt(i,j)
        olr(i,j)  = lwupt(i,j)
        glw(i,j)  = lwdnb(i,j)
      endif
    enddo

    !------------------------------------------
    ! slant-path shortwave:  atmosphere of the tilted columns
    ! (surface albedo and cos(zenith) stay those of the surface point)

    IF( slant .and. nday.gt.0 .and. terrain_flag )THEN
      ! over terrain:  the column's own pressures (plev, play, and so o3v,
      ! as filled above);  temperature, water vapor and clouds from the
      ! tilted column (water paths times the column's own layer mass)
      do icb=1,ncb
        c = min(c0+icb-1,ntot)
        j = (c-1)/ni + 1
        i = c - (j-1)*ni
        do k=1,nk
          dp = (plev(icb,k)-plev(icb,k+1))/g*1000.0_wp
          tlay(icb,k)   = min(tmax,max(tmin,real(fsl(i,j,k,3),wp)))
          h2o(icb,k)    = fsl(i,j,k,4)
          lwp(icb,k)    = dp*fsl(i,j,k,5)
          iwp(icb,k)    = dp*fsl(i,j,k,6)
          rel(icb,k)    = fsl(i,j,k,7)
          dei(icb,k)    = fsl(i,j,k,8)
        enddo
        ptop = plev(icb,kt)
        tofs = tlay(icb,nk) - t_std(play(icb,nk))
        qtop = h2o(icb,nk)
        do m=1,nbuf
          tlay(icb,nk+m) = min(tmax,max(tmin,t_std(play(icb,nk+m))+tofs*play(icb,nk+m)/ptop))
          h2o(icb,nk+m)  = qtop
        enddo
      enddo
      call check( gas%set_vmr('h2o', h2o) )
    ELSEIF( slant .and. nday.gt.0 )THEN
      !$ACC parallel loop gang vector private(c,i,j,k,m,ptop,tofs,qtop,pb)
      do icb=1,ncb
        c = min(c0+icb-1,ntot)
        j = (c-1)/ni + 1
        i = c - (j-1)*ni
        plev(icb,1) = p8w(i,j,1)
        do k=1,nk
          plev(icb,k+1) = plev(icb,k) - fsl(i,j,k,1)
          play(icb,k)   = plev(icb,k) - fsl(i,j,k,2)
          tlay(icb,k)   = min(tmax,max(tmin,real(fsl(i,j,k,3),wp)))
          h2o(icb,k)    = fsl(i,j,k,4)
          lwp(icb,k)    = fsl(i,j,k,5)
          iwp(icb,k)    = fsl(i,j,k,6)
          rel(icb,k)    = fsl(i,j,k,7)
          dei(icb,k)    = fsl(i,j,k,8)
        enddo
        ptop = plev(icb,kt)
        tofs = tlay(icb,nk) - t_std(play(icb,nk))
        qtop = h2o(icb,nk)
        call buffer_levels(ptop,pb)
        do m=1,nbuf
          plev(icb,kt+m) = pb(m)
          play(icb,nk+m) = sqrt(plev(icb,kt+m-1)*plev(icb,kt+m))
          tlay(icb,nk+m) = min(tmax,max(tmin,t_std(play(icb,nk+m))+tofs*play(icb,nk+m)/ptop))
          h2o(icb,nk+m)  = qtop
        enddo
        do k=1,nlay
          o3v(icb,k) = o3vmr(play(icb,k))
        enddo
      enddo
      call check( gas%set_vmr('h2o', h2o) )
      call check( gas%set_vmr('o3',  o3v) )
    ENDIF

    !------------------------------------------
    ! shortwave (only if the sun is up somewhere in this block)

    IF( nday.gt.0 )THEN
      call check( k_sw%gas_optics(play, plev, tlay, gas, atm_sw, toa) )
      ngpt = ngs
      ! scale the incoming flux to CM1's solar constant; zero at night
      !$ACC parallel loop gang vector private(c,i,j,m,tsum)
      do icb=1,ncb
        c = min(c0+icb-1,ntot)
        j = (c-1)/ni + 1
        i = c - (j-1)*ni
        tsum = 0.0_wp
        do m=1,ngpt
          tsum = tsum + toa(icb,m)
        enddo
        if( coszen(i,j).gt.0.0 )then
          tsum = solcon/tsum
        else
          tsum = 0.0_wp
        endif
        do m=1,ngpt
          toa(icb,m) = toa(icb,m)*tsum
        enddo
      enddo
      flx%flux_up => suc
      flx%flux_dn => sdc
      flx%flux_dn_dir => fdirc
      call check( rte_sw(atm_sw, mu0, toa, albdir, albdif, flx) )
      call check( c_sw%cloud_optics(lwp, iwp, rel, dei, cld_sw) )
      call check( cld_sw%delta_scale() )
      call check( cld_sw%increment(atm_sw) )
      flx%flux_up => su
      flx%flux_dn => sd
      flx%flux_dn_dir => fdir
      call check( rte_sw(atm_sw, mu0, toa, albdir, albdif, flx) )
      nullify(flx%flux_dn_dir)
    ELSE
      !$ACC parallel loop gang vector collapse(2)
      do k=1,nlay+1
      do icb=1,ncb
        su(icb,k) = 0.0_wp
        sd(icb,k) = 0.0_wp
        suc(icb,k) = 0.0_wp
        sdc(icb,k) = 0.0_wp
        fdir(icb,k) = 0.0_wp
        fdirc(icb,k) = 0.0_wp
      enddo
      enddo
    ENDIF

    !------------------------------------------
    ! shortwave heating rates and TOA upward fluxes:  directly, or (slant)
    ! in ftmp, to be moved back from the tilted columns after all blocks

    IF( slant )THEN
      !$ACC parallel loop gang vector private(c,i,j,k,dp)
      do icb=1,ncb
        c = c0+icb-1
        if( c.le.ntot )then
          j = (c-1)/ni + 1
          i = c - (j-1)*ni
          do k=1,nk
            dp = gocp/(plev(icb,k)-plev(icb,k+1))
            ftmp(i,j,k,1) = dp*( (sd(icb,k+1)-su(icb,k+1)) - (sd(icb,k)-su(icb,k)) )
            ftmp(i,j,k,2) = dp*( (sdc(icb,k+1)-suc(icb,k+1)) - (sdc(icb,k)-suc(icb,k)) )
            ftmp(i,j,k,3) = 0.0
            ftmp(i,j,k,4) = 0.0
          enddo
          ftmp(i,j,nk,3) = su(icb,nlay+1)
          ftmp(i,j,nk,4) = suc(icb,nlay+1)
        endif
      enddo
    ELSE
      !$ACC parallel loop gang vector private(c,i,j,k,dp)
      do icb=1,ncb
        c = c0+icb-1
        if( c.le.ntot )then
          j = (c-1)/ni + 1
          i = c - (j-1)*ni
          do k=1,nk
            dp = gocp/(plev(icb,k)-plev(icb,k+1))
            swten(i,j,k)  = dp*( (sd(icb,k+1)-su(icb,k+1)) - (sd(icb,k)-su(icb,k)) )
            swtenc(i,j,k) = dp*( (sdc(icb,k+1)-suc(icb,k+1)) - (sdc(icb,k)-suc(icb,k)) )
          enddo
          swupt(i,j)  = su(icb,nlay+1)
          swuptc(i,j) = suc(icb,nlay+1)
        endif
      enddo
    ENDIF

    ! shortwave fluxes at the surface (and incoming at TOA)
    !$ACC parallel loop gang vector private(c,i,j)
    do icb=1,ncb
      c = c0+icb-1
      if( c.le.ntot )then
        j = (c-1)/ni + 1
        i = c - (j-1)*ni
        swdnt(i,j)  = sd(icb,nlay+1)
        swdntc(i,j) = sdc(icb,nlay+1)
        swupb(i,j)  = su(icb,1)
        swupbc(i,j) = suc(icb,1)
        swdnb(i,j)  = sd(icb,1)
        swdnbc(i,j) = sdc(icb,1)
        gsw(i,j)  = swdnb(i,j) - swupb(i,j)
        swcf(i,j) = (swdnt(i,j)-swupt(i,j)) - (swdntc(i,j)-swuptc(i,j))   ! (slant:  redone below)
        coszr(i,j) = coszen(i,j)
        swddir(i,j) = fdir(icb,1)
        swddif(i,j) = swdnb(i,j) - swddir(i,j)
        if( coszen(i,j).gt.0.0 )then
          swddni(i,j) = swddir(i,j)/coszen(i,j)
        else
          swddni(i,j) = 0.0
        endif
      endif
    enddo

  enddo  blocks

  !------------------------------------------
  !  slant-path shortwave:  move heating rates and TOA upward fluxes from
  !  the tilted columns back to where they were computed (inverse shifts)

  IF( slant )THEN
    call shift_dir(ftmp,fsl,4,2,myb)
    call shift_dir(fsl,ftmp,4,1,mxb)
    if( terrain_flag ) call slant_back_ter(zf,ftmp)
    !$ACC parallel loop gang vector collapse(2) private(k)
    do j=1,nj
    do i=1,ni
      do k=1,nk
        swten(i,j,k)  = ftmp(i,j,k,1)
        swtenc(i,j,k) = ftmp(i,j,k,2)
      enddo
      swupt(i,j)  = ftmp(i,j,nk,3)
      swuptc(i,j) = ftmp(i,j,nk,4)
      swcf(i,j) = (swdnt(i,j)-swupt(i,j)) - (swdntc(i,j)-swuptc(i,j))
    enddo
    enddo
  ENDIF

  end subroutine rrtmgp_cm1_run

!-----------------------------------------------------------------------

  END MODULE rad_rrtmgp_module
#endif
