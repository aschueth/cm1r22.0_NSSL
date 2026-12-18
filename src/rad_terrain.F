  MODULE rad_terrain_module

!-----------------------------------------------------------------------
!  rad_terrain = 1 (radopt = 2 or 3, terrain_flag):  slope, aspect and
!  terrain shadows in the surface shortwave.
!
!  The radiation schemes return the direct and diffuse shortwave on a
!  horizontal surface.  Per unit horizontal area, a sloped surface gets
!  the direct beam times
!
!     f = cos(i)/(cos(slope)*cos(zenith)) = 1 - (dzs/dx*ex + dzs/dy*ey)/cos(zenith)
!
!  (i = angle between the sun and the surface normal;  (ex, ey) = the
!  horizontal part of the unit vector toward the sun, x east, y north),
!  0 where the surface faces away from the sun.  Over a closed region the
!  mean of f is 1, so the domain total of the direct beam is unchanged
!  (apart from the shadows).  A point is in the shadow of the terrain if
!  the ray toward the sun passes below the ground anywhere in the domain
!  (marched in steps of half a grid spacing, the terrain bilinear between
!  scalar points);  then f = 0.  The diffuse shortwave is unchanged (no
!  sky-view factor).  The surface fields adjusted:  swddir (and swddni
!  in shadows), swdnb, swupb (the albedo times the change of the direct
!  beam) and gsw (the net, which the surface models use).  Clear-sky
!  surface diagnostics are not adjusted, nor the heating of the
!  atmosphere.  The terrain beyond the domain is not known:  rays stop at
!  the edge.  The terrain gradient is centred (one-sided at the edges of
!  the domain) from the terrain of the whole domain, so the results do
!  not depend on the number of processors.  Shadows need a uniform
!  horizontal grid (stretch_x = stretch_y = 0;  otherwise slope and
!  aspect only).  The sun direction is that of each point (latitude and
!  hour angle, as cos(zenith));  x is taken as east (the external grid's
!  rotation from north is not accounted for).
!-----------------------------------------------------------------------

  implicit none

  private
  public :: rad_terrain_sfc

  real, allocatable, save, dimension(:,:) :: zg
  real, save :: zgmax
  logical, save :: have_zg = .false.

  CONTAINS

!-----------------------------------------------------------------------

  subroutine rad_terrain_sfc(zf,coszen,hrang,xlat,albd,swdnb,swupb,swddir,swddni,gsw)
  use input, only : ib,ie,jb,je,kb,ke,ibr,ier,jbr,jer,ibl,iel,jbl,jel,ni,nj,nx,ny,  &
                    dx,dy,myi,myj,myid,terrain_flag,tmove,rad_terrain,rad_declin,     &
                    stretch_x,stretch_y
  use constants, only : pi
#ifdef MPI
  use mpi
#endif
  implicit none
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
  real, intent(in), dimension(ibr:ier,jbr:jer) :: coszen,hrang,xlat
  real, intent(in), dimension(ibl:iel,jbl:jel) :: albd
  real, intent(inout), dimension(ibr:ier,jbr:jer) :: swdnb,swupb,swddir,swddni
  real, intent(inout), dimension(ibl:iel,jbl:jel) :: gsw

  integer :: i,j,gi,gj,ierr
  real :: cz,lat,ex,ey,sz,zx,zy,f,dnew,ddir
  logical :: shade,shadows
  integer :: nsh
#ifdef MPI
  integer :: nall
#endif

  if( rad_terrain.ne.1 .or. .not. terrain_flag ) return

  ! terrain of the whole domain (again every time if it moves)
  if( .not. have_zg .or. tmove )then
    if( .not. allocated(zg) ) allocate( zg(nx,ny) )
    zg = 0.0
    do j=1,nj
    do i=1,ni
      zg((myi-1)*ni+i,(myj-1)*nj+j) = zf(i,j,1)
    enddo
    enddo
#ifdef MPI
    ! (each value from one rank, zeros elsewhere:  exact)
    call MPI_ALLREDUCE(MPI_IN_PLACE,zg,nx*ny,MPI_REAL,MPI_SUM,MPI_COMM_WORLD,ierr)
#endif
    zgmax = maxval(zg)
    have_zg = .true.
  endif

  shadows = ( stretch_x.eq.0 .and. stretch_y.eq.0 )
  nsh = 0

  do j=1,nj
  do i=1,ni
    cz = coszen(i,j)
    if( cz.le.0.0 ) cycle
    gi = (myi-1)*ni+i
    gj = (myj-1)*nj+j
    ! horizontal part of the unit vector toward the sun (east, north)
    lat = xlat(i,j)*pi/180.0
    ex = -cos(rad_declin)*sin(hrang(i,j))
    ey =  sin(rad_declin)*cos(lat) - cos(rad_declin)*sin(lat)*cos(hrang(i,j))
    ! terrain gradient
    if( gi.eq.1 )then
      zx = (zg(2,gj)-zg(1,gj))/dx
    elseif( gi.eq.nx )then
      zx = (zg(nx,gj)-zg(nx-1,gj))/dx
    else
      zx = (zg(gi+1,gj)-zg(gi-1,gj))/(2.0*dx)
    endif
    if( gj.eq.1 )then
      zy = (zg(gi,2)-zg(gi,1))/dy
    elseif( gj.eq.ny )then
      zy = (zg(gi,ny)-zg(gi,ny-1))/dy
    else
      zy = (zg(gi,gj+1)-zg(gi,gj-1))/(2.0*dy)
    endif
    f = max( 0.0 , 1.0 - (zx*ex+zy*ey)/cz )
    shade = .false.
    sz = sqrt(ex*ex+ey*ey)
    if( shadows .and. sz.gt.1.0e-6 ) shade = in_shadow(gi,gj,ex/sz,ey/sz,cz/sz)
    if( shade )then
      f = 0.0
      nsh = nsh+1
    endif
    ddir = swddir(i,j)
    dnew = f*ddir
    swddir(i,j) = dnew
    swdnb(i,j) = swdnb(i,j) + (dnew-ddir)
    swupb(i,j) = swupb(i,j) + albd(i,j)*(dnew-ddir)
    gsw(i,j) = swdnb(i,j) - swupb(i,j)
    if( shade ) swddni(i,j) = 0.0
  enddo
  enddo

#ifdef MPI
  call MPI_REDUCE(nsh,nall,1,MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,ierr)
  nsh = nall
#endif
  if( myid.eq.0 )then
    ! sun at this rank's first point (degrees;  azimuth clockwise from north)
    lat = xlat(1,1)*pi/180.0
    ex = -cos(rad_declin)*sin(hrang(1,1))
    ey =  sin(rad_declin)*cos(lat) - cos(rad_declin)*sin(lat)*cos(hrang(1,1))
    print 100,acos(max(-1.0,min(1.0,coszen(1,1))))*180.0/pi,  &
              mod(atan2(ex,ey)*180.0/pi+360.0,360.0),nsh
100 format('   rad_terrain:  zenith =',f7.3,'   azimuth =',f8.3,'   points in terrain shadow:',i9)
  endif

  CONTAINS

    logical function in_shadow(gi,gj,ux,uy,cot)
    ! the ray from the ground at (gi,gj) toward the sun (horizontal unit
    ! vector ux, uy;  rise cot per meter) below the terrain anywhere?
    integer, intent(in) :: gi,gj
    real, intent(in) :: ux,uy,cot
    real :: ds,s,x,y,zr,z0,zt,wx,wy
    integer :: ii,jj
    in_shadow = .false.
    ds = 0.5*min(dx,dy)
    z0 = zg(gi,gj)
    s = ds
    do
      zr = z0 + s*cot
      if( zr.ge.zgmax ) exit
      ! position in grid units (scalar point gi at x = gi)
      x = real(gi) + s*ux/dx
      y = real(gj) + s*uy/dy
      if( x.lt.1.0 .or. x.gt.real(nx) .or. y.lt.1.0 .or. y.gt.real(ny) ) exit
      ii = min( nx-1 , int(x) )
      jj = min( ny-1 , int(y) )
      wx = x-real(ii)
      wy = y-real(jj)
      zt = (1.0-wy)*( (1.0-wx)*zg(ii,jj  ) + wx*zg(ii+1,jj  ) )  &
          +      wy *( (1.0-wx)*zg(ii,jj+1) + wx*zg(ii+1,jj+1) )
      if( zt.gt.zr )then
        in_shadow = .true.
        exit
      endif
      s = s+ds
    enddo
    end function in_shadow

  end subroutine rad_terrain_sfc

  END MODULE rad_terrain_module
