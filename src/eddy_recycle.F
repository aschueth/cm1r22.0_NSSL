  module eddy_recycle
  implicit none

  private
  public :: do_recycle,do_eddy_recyw,do_eddy_recye,do_eddy_recys,do_eddy_recyn,    &
            eddy_recycle_setup,eddy_recycling_indices,                             &
            urecy,vrecy,wrecy,nrecy,krecy,trecy,qrecy,erecy,tscale0,tscalefac,     &
            irecywe,jrecywe,irecysn,jrecysn,recy_width,recy_depth,                 &
            recy_cap_w,recy_cap_e,recy_cap_s,recy_cap_n,                           &
            recy_inj_w,recy_inj_e,recy_inj_s,recy_inj_n,taumax
            


    logical :: do_recycle
    real :: recy_width,recy_depth
    real :: recy_cap_w,recy_cap_s,recy_cap_e,recy_cap_n
    real :: recy_inj_w,recy_inj_s,recy_inj_e,recy_inj_n
    integer :: irecywe,jrecywe,irecysn,jrecysn,krecy
    integer :: nrecy,urecy,vrecy,wrecy,trecy,qrecy,erecy
    real :: tscale0

    integer :: wirc1,wirc2,wirc
    integer :: wircs1,wircs2,wircs,wirb
    integer :: wiri1,wiri2,wiri
    integer :: wiris1,wiris2,wiris,wirisb

    integer :: eirc1,eirc2,eirc
    integer :: eircs1,eircs2,eircs,eirb
    integer :: eiri1,eiri2,eiri
    integer :: eiris1,eiris2,eiris,eirisb

    integer :: sjrc1,sjrc2,sjrc
    integer :: sjrcs1,sjrcs2,sjrcs,sjrb
    integer :: sjri1,sjri2,sjri
    integer :: sjris1,sjris2,sjris,sjrisb

    integer :: njrc1,njrc2,njrc
    integer :: njrcs1,njrcs2,njrcs,njrb
    integer :: njri1,njri2,njri
    integer :: njris1,njris2,njris,njrisb

    integer, parameter :: tscalefac =  4.0

    real, parameter :: velmin = 0.1
    real, parameter :: velmax = 0.2

    real, parameter :: taumax = 10800.0

    integer, parameter :: undef = -999

  CONTAINS

!-----------------------------------------------------------------------

    subroutine eddy_recycle_setup


    ! cm1r21.0:  Eddy recycling parameters are now specified in 
    !            namelist.input (see param18 section)


    end subroutine eddy_recycle_setup

!-----------------------------------------------------------------------
!   Eddy recycler on west side of domain:

    subroutine do_eddy_recyw(dt,xh,xf,yh,yf,zh,zf,dum1,dum2,cm0,eimask,  &
                             rmh,u3d,v3d,w3d,th3d,q3d,tke3d,            &
                             uten1,vten1,wten1,thten1,qten,tketen,      &
                             recywe,out3d,recy_cap,recy_inj,recy_wsp,recy_tau,timavg,adtlast,tscale)

    use input
    use constants, only : cmemin

      implicit none

      real, intent(in) :: dt
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(ib:ie+1) :: xf
      real, intent(in), dimension(jb:je) :: yh
      real, intent(in), dimension(jb:je+1) :: yf
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh,rmh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1,dum2
      real, intent(in), dimension(ib:ie,jb:je) :: cm0,eimask
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th3d
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: q3d
      real, intent(in), dimension(ibt:iet,jbt:jet,kbt:ket) :: tke3d
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: uten1
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: vten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: thten1
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qten
      real, intent(inout), dimension(ibt:iet,jbt:jet,kbt:ket) :: tketen
      real, intent(inout), dimension(irecywe,jrecywe,krecy,nrecy) :: recywe
      real, intent(inout) , dimension(ib3d:ie3d,jb3d:je3d,kb3d:ke3d,nout3d) :: out3d
      integer, intent(inout), dimension(ib:ie,jb:je) :: recy_cap,recy_inj
      real, intent(inout), dimension(ib:ie,jb:je) :: recy_wsp,recy_tau
      real, intent(in), dimension(ibta:ieta,jbta:jeta,kbta:keta,ntavr) :: timavg
      double precision, intent(in) :: adtlast
      real, intent(in) :: tscale

      integer :: i,j,k,n,nn,ii,proc,ircst,irbt,irist,irisbt
      real :: tem
      double precision :: uavg

    !---------------------------------------------------------------------------
    !  step 1: populate recywe arrays (data to be recycled)

#ifndef MPI
          ! single-proc, shared memory:

          do k=1,krecy
          do j=1,nj
          do i=wirc1,wirc2+1
            ii = i-wirc1+1
            recywe(ii,j,k,urecy) = u3d(i,j,k)-timavg(i,j,k,utav)
          enddo
          enddo
          enddo

          do k=1,krecy
          do j=1,nj+1
          do i=wirc1,wirc2
            ii = i-wirc1+1
            recywe(ii,j,k,vrecy) = v3d(i,j,k)-timavg(i,j,k,vtav)
          enddo
          enddo
          enddo
  ! comp1a ! foo1 !

          do k=1,krecy
          do j=1,nj
          do i=wirc1,wirc2
            ii = i-wirc1+1
            recywe(ii,j,k,wrecy) = w3d(i,j,k)-timavg(i,j,k,wtav)
            recywe(ii,j,k,trecy) = th3d(i,j,k)-timavg(i,j,k,ttav)
          enddo
          enddo
          enddo

          ! diagnostic:
          do j=1,nj
          do i=wirc1,wirc2
            if( cm0(i,j).gt.cmemin )  &
            recy_cap(i,j) = 1.0
          enddo
          enddo

          if( imoist.eq.1 )then
            do k=1,krecy
            do j=1,nj
            do i=wirc1,wirc2
              ii = i-wirc1+1
              recywe(ii,j,k,qrecy) = q3d(i,j,k,nqv)-timavg(i,j,k,qtav)
            enddo
            enddo
            enddo
          endif

          if( etav.ge.1 )then
            do k=2,krecy
            do j=1,nj
            do i=wirc1,wirc2
              ii = i-wirc1+1
              recywe(ii,j,k,erecy) = tke3d(i,j,k)-timavg(i,j,k,etav)
            enddo
            enddo
            enddo
          endif

#else
    !---------------------------------------------------------------------------
    !  MPI step 1: if west-most proc already owns some data

        IF( myi.eq.1 )THEN

          if( wirb.ge.1 )then
            do k=1,krecy
            do j=1,nj
            do i=wircs1,wircs2+1
              ii = wirb + (i-wircs1)
              recywe(ii,j,k,urecy) = u3d(i,j,k)-timavg(i,j,k,utav)
            enddo
            enddo
            enddo

            do k=1,krecy
            do j=1,nj+1
            do i=wircs1,wircs2
              ii = wirb + (i-wircs1)
              recywe(ii,j,k,vrecy) = v3d(i,j,k)-timavg(i,j,k,vtav)
            enddo
            enddo
            enddo
  ! comp2a ! foo1 !

            do k=1,krecy
            do j=1,nj
            do i=wircs1,wircs2
              ii = wirb + (i-wircs1)
              recywe(ii,j,k,wrecy) = w3d(i,j,k)-timavg(i,j,k,wtav)
              recywe(ii,j,k,trecy) = th3d(i,j,k)-timavg(i,j,k,ttav)
            enddo
            enddo
            enddo

            ! diagnostic:
            do j=1,nj
            do i=wircs1,wircs2
              if( cm0(i,j).gt.cmemin )  &
              recy_cap(i,j) = 1.0
            enddo
            enddo

  ! comp3a !
            if( imoist.eq.1 )then
              do k=1,krecy
              do j=1,nj
              do i=wircs1,wircs2
                ii = wirb + (i-wircs1)
                recywe(ii,j,k,qrecy) = q3d(i,j,k,nqv)-timavg(i,j,k,qtav)
              enddo
              enddo
              enddo
            endif

            if( etav.ge.1 )then
              do k=1,krecy
              do j=1,nj
              do i=wircs1,wircs2
                ii = wirb + (i-wircs1)
                recywe(ii,j,k,erecy) = tke3d(i,j,k)-timavg(i,j,k,etav)
              enddo
              enddo
              enddo
            endif

          endif

        ENDIF

    !---------------------------------------------------------------------------

      call     collect_data_we(wircs,wircs1,wirb,recywe,dum1,u3d,v3d,w3d,th3d,tke3d,q3d,timavg,recy_cap,cm0)

      call     distribute_data_we(wiris,wirisb,recywe,dum1)

      !  end MPI section
      !-------------------------------------------------------------------------
#endif


      !-------------------------------------------------------------------------
      !  get tau (nudging timescale):

      tem = dz/(zf(1,1,krecy+1)-zf(1,1,1))

      do j=0,nj+1
      do i=0,ni+1
        if( eimask(i,j).gt.0.1 .or. eimask(i-1,j).gt.0.1 .or. eimask(i,j-1).gt.0.1    &
                               .or. eimask(i+1,j).gt.0.1 .or. eimask(i,j+1).gt.0.1 )then
  ! comp6a !
          uavg = 0.0d0
          do k=1,krecy
            uavg = uavg + 0.5*(timavg(i,j,k,utav)+timavg(i+1,j,k,utav))*rmh(i,j,k)
          enddo
          uavg = uavg*tem
          recy_wsp(i,j) = uavg
          if( uavg.lt. velmin )then
            recy_tau(i,j) = taumax
          elseif( uavg.gt. velmax )then
            recy_tau(i,j) = tscale
          else
            recy_tau(i,j) = taumax + (tscale-taumax)*(uavg-  velmin )/(  velmax -  velmin )
          endif
        endif
      enddo
      enddo

    do j=1,nj+1
    do i=1,ni+1
      ! interpolate to u points (store in dum2 k=1):
      dum2(i,j,1) = 0.5*(recy_tau(i,j)+recy_tau(i-1,j))
      ! interpolate to v points (store in dum2 k=2):
      dum2(i,j,2) = 0.5*(recy_tau(i,j)+recy_tau(i,j-1))
    enddo
    enddo

      !-------------------------------------------------------------------------
      ! get recycle tendencies:

    do j=0,nj+2
    do i=0,ni+2
      dum2(i,j,3) = 0.5*(cm0(i,j)+cm0(i-1,j))
      dum2(i,j,4) = 0.5*(cm0(i,j)+cm0(i,j-1))
      dum2(i,j,5) = 0.5*(eimask(i,j)+eimask(i-1,j))
      dum2(i,j,6) = 0.5*(eimask(i,j)+eimask(i,j-1))
    enddo
    enddo

  ! comp8a !
      call     recy_tendencywe(recywe(1,1,1,urecy),1 ,0 ,0 ,u3d  ,timavg(ibta,jbta,kbta,utav),uten1 ,recy_inj,dum2(ib,jb,3),dum2(ib,jb,5),out3d, 1, 7,13,zh,wiris1,wiris2,wirisb,dum2(ib,jb,1))
      call     recy_tendencywe(recywe(1,1,1,vrecy),0 ,1 ,0 ,v3d  ,timavg(ibta,jbta,kbta,vtav),vten1 ,recy_inj,dum2(ib,jb,4),dum2(ib,jb,6),out3d, 2, 8,14,zh,wiris1,wiris2,wirisb,dum2(ib,jb,2))
      call     recy_tendencywe(recywe(1,1,1,wrecy),0 ,0 ,1 ,w3d  ,timavg(ibta,jbta,kbta,wtav),wten1 ,recy_inj,cm0,eimask,out3d, 3, 9,15,zf,wiris1,wiris2,wirisb,recy_tau)
      call     recy_tendencywe(recywe(1,1,1,trecy),0 ,0 ,0 ,th3d ,timavg(ibta,jbta,kbta,ttav),thten1,recy_inj,cm0,eimask,out3d, 4,10,16,zh,wiris1,wiris2,wirisb,recy_tau)
      if( etav.ge.1 )  &
      call     recy_tendencywe(recywe(1,1,1,erecy),0 ,0 ,1 ,tke3d,timavg(ibta,jbta,kbta,etav),tketen,recy_inj,cm0,eimask,out3d, 5,11,17,zf,wiris1,wiris2,wirisb,recy_tau)
      if( imoist.eq.1 )  &
      call     recy_tendencywe(recywe(1,1,1,qrecy),0 ,0 ,0 ,q3d(ib,jb,kb,nqv),timavg(ibta,jbta,kbta,qtav),qten(ib,jb,kb,nqv),recy_inj,cm0,eimask,out3d, 6,12,18,zh,wiris1,wiris2,wirisb,recy_tau)

    end subroutine do_eddy_recyw

!-----------------------------------------------------------------------
!   Eddy recycler on east side of domain:

    subroutine do_eddy_recye(dt,xh,xf,yh,yf,zh,zf,dum1,dum2,cm0,eimask,  &
                             rmh,u3d,v3d,w3d,th3d,q3d,tke3d,            &
                             uten1,vten1,wten1,thten1,qten,tketen,      &
                             recywe,out3d,recy_cap,recy_inj,recy_wsp,recy_tau,timavg,adtlast,tscale)

    use input
    use constants, only : cmemin

      implicit none

      real, intent(in) :: dt
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(ib:ie+1) :: xf
      real, intent(in), dimension(jb:je) :: yh
      real, intent(in), dimension(jb:je+1) :: yf
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh,rmh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1,dum2
      real, intent(in), dimension(ib:ie,jb:je) :: cm0,eimask
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th3d
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: q3d
      real, intent(in), dimension(ibt:iet,jbt:jet,kbt:ket) :: tke3d
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: uten1
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: vten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: thten1
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qten
      real, intent(inout), dimension(ibt:iet,jbt:jet,kbt:ket) :: tketen
      real, intent(inout), dimension(irecywe,jrecywe,krecy,nrecy) :: recywe
      real, intent(inout) , dimension(ib3d:ie3d,jb3d:je3d,kb3d:ke3d,nout3d) :: out3d
      integer, intent(inout), dimension(ib:ie,jb:je) :: recy_cap,recy_inj
      real, intent(inout), dimension(ib:ie,jb:je) :: recy_wsp,recy_tau
      real, intent(in), dimension(ibta:ieta,jbta:jeta,kbta:keta,ntavr) :: timavg
      double precision, intent(in) :: adtlast
      real, intent(in) :: tscale

      integer :: i,j,k,n,nn,ii,proc,ircst,irbt,irist,irisbt
      real :: tem
      double precision :: uavg

    !---------------------------------------------------------------------------
    !  step 1: populate recywe arrays (data to be recycled)

#ifndef MPI
          ! single-proc, shared memory:

          do k=1,krecy
          do j=1,nj
          do i=eirc1,eirc2+1
            ii = i-eirc1+1
            recywe(ii,j,k,urecy) = u3d(i,j,k)-timavg(i,j,k,utav)
          enddo
          enddo
          enddo

          do k=1,krecy
          do j=1,nj+1
          do i=eirc1,eirc2
            ii = i-eirc1+1
            recywe(ii,j,k,vrecy) = v3d(i,j,k)-timavg(i,j,k,vtav)
          enddo
          enddo
          enddo
  ! comp1a !

          do k=1,krecy
          do j=1,nj
          do i=eirc1,eirc2
            ii = i-eirc1+1
            recywe(ii,j,k,wrecy) = w3d(i,j,k)-timavg(i,j,k,wtav)
            recywe(ii,j,k,trecy) = th3d(i,j,k)-timavg(i,j,k,ttav)
          enddo
          enddo
          enddo

          ! diagnostic:
          do j=1,nj
          do i=eirc1,eirc2
            if( cm0(i,j).gt.cmemin )  &
            recy_cap(i,j) = 1.0
          enddo
          enddo

          if( imoist.eq.1 )then
            do k=1,krecy
            do j=1,nj
            do i=eirc1,eirc2
              ii = i-eirc1+1
              recywe(ii,j,k,qrecy) = q3d(i,j,k,nqv)-timavg(i,j,k,qtav)
            enddo
            enddo
            enddo
          endif

          if( etav.ge.1 )then
            do k=2,krecy
            do j=1,nj
            do i=eirc1,eirc2
              ii = i-eirc1+1
              recywe(ii,j,k,erecy) = tke3d(i,j,k)-timavg(i,j,k,etav)
            enddo
            enddo
            enddo
          endif

#else
    !---------------------------------------------------------------------------
    !  MPI step 1: if west-most proc already owns some data

        IF( myi.eq.1 )THEN

          if( eirb.ge.1 )then
            do k=1,krecy
            do j=1,nj
            do i=eircs1,eircs2+1
              ii = eirb + (i-eircs1)
              recywe(ii,j,k,urecy) = u3d(i,j,k)-timavg(i,j,k,utav)
            enddo
            enddo
            enddo

            do k=1,krecy
            do j=1,nj+1
            do i=eircs1,eircs2
              ii = eirb + (i-eircs1)
              recywe(ii,j,k,vrecy) = v3d(i,j,k)-timavg(i,j,k,vtav)
            enddo
            enddo
            enddo
  ! comp2a !

            do k=1,krecy
            do j=1,nj
            do i=eircs1,eircs2
              ii = eirb + (i-eircs1)
              recywe(ii,j,k,wrecy) = w3d(i,j,k)-timavg(i,j,k,wtav)
              recywe(ii,j,k,trecy) = th3d(i,j,k)-timavg(i,j,k,ttav)
            enddo
            enddo
            enddo

            ! diagnostic:
            do j=1,nj
            do i=eircs1,eircs2
              if( cm0(i,j).gt.cmemin )  &
              recy_cap(i,j) = 1.0
            enddo
            enddo

  ! comp3a !
            if( imoist.eq.1 )then
              do k=1,krecy
              do j=1,nj
              do i=eircs1,eircs2
                ii = eirb + (i-eircs1)
                recywe(ii,j,k,qrecy) = q3d(i,j,k,nqv)-timavg(i,j,k,qtav)
              enddo
              enddo
              enddo
            endif

            if( etav.ge.1 )then
              do k=1,krecy
              do j=1,nj
              do i=eircs1,eircs2
                ii = eirb + (i-eircs1)
                recywe(ii,j,k,erecy) = tke3d(i,j,k)-timavg(i,j,k,etav)
              enddo
              enddo
              enddo
            endif

          endif

        ENDIF

    !---------------------------------------------------------------------------

      call     collect_data_we(eircs,eircs1,eirb,recywe,dum1,u3d,v3d,w3d,th3d,tke3d,q3d,timavg,recy_cap,cm0)

      call     distribute_data_we(eiris,eirisb,recywe,dum1)

      !  end MPI section
      !-------------------------------------------------------------------------
#endif


      !-------------------------------------------------------------------------
      !  get tau (nudging timescale):

      tem = dz/(zf(1,1,krecy+1)-zf(1,1,1))

      do j=0,nj+1
      do i=0,ni+1
        if( eimask(i,j).gt.0.1 .or. eimask(i-1,j).gt.0.1 .or. eimask(i,j-1).gt.0.1    &
                               .or. eimask(i+1,j).gt.0.1 .or. eimask(i,j+1).gt.0.1 )then
  ! comp6a !
          uavg = 0.0d0
          do k=1,krecy
            uavg = uavg + 0.5*(timavg(i,j,k,utav)+timavg(i+1,j,k,utav))*rmh(i,j,k)
          enddo
          uavg = uavg*tem
          recy_wsp(i,j) = uavg
          if( uavg.gt.-velmin )then
            recy_tau(i,j) = taumax
          elseif( uavg.lt.-velmax )then
            recy_tau(i,j) = tscale
          else
            recy_tau(i,j) = taumax + (tscale-taumax)*(uavg-(-velmin))/((-velmax)-(-velmin))
          endif
        endif
      enddo
      enddo

    do j=1,nj+1
    do i=1,ni+1
      ! interpolate to u points (store in dum2 k=1):
      dum2(i,j,1) = 0.5*(recy_tau(i,j)+recy_tau(i-1,j))
      ! interpolate to v points (store in dum2 k=2):
      dum2(i,j,2) = 0.5*(recy_tau(i,j)+recy_tau(i,j-1))
    enddo
    enddo

      !-------------------------------------------------------------------------
      ! get recycle tendencies:

    do j=0,nj+2
    do i=0,ni+2
      dum2(i,j,3) = 0.5*(cm0(i,j)+cm0(i-1,j))
      dum2(i,j,4) = 0.5*(cm0(i,j)+cm0(i,j-1))
      dum2(i,j,5) = 0.5*(eimask(i,j)+eimask(i-1,j))
      dum2(i,j,6) = 0.5*(eimask(i,j)+eimask(i,j-1))
    enddo
    enddo

  ! comp8a !
      call     recy_tendencywe(recywe(1,1,1,urecy),1 ,0 ,0 ,u3d  ,timavg(ibta,jbta,kbta,utav),uten1 ,recy_inj,dum2(ib,jb,3),dum2(ib,jb,5),out3d, 1, 7,13,zh,eiris1,eiris2,eirisb,dum2(ib,jb,1))
      call     recy_tendencywe(recywe(1,1,1,vrecy),0 ,1 ,0 ,v3d  ,timavg(ibta,jbta,kbta,vtav),vten1 ,recy_inj,dum2(ib,jb,4),dum2(ib,jb,6),out3d, 2, 8,14,zh,eiris1,eiris2,eirisb,dum2(ib,jb,2))
      call     recy_tendencywe(recywe(1,1,1,wrecy),0 ,0 ,1 ,w3d  ,timavg(ibta,jbta,kbta,wtav),wten1 ,recy_inj,cm0,eimask,out3d, 3, 9,15,zf,eiris1,eiris2,eirisb,recy_tau)
      call     recy_tendencywe(recywe(1,1,1,trecy),0 ,0 ,0 ,th3d ,timavg(ibta,jbta,kbta,ttav),thten1,recy_inj,cm0,eimask,out3d, 4,10,16,zh,eiris1,eiris2,eirisb,recy_tau)
      if( etav.ge.1 )  &
      call     recy_tendencywe(recywe(1,1,1,erecy),0 ,0 ,1 ,tke3d,timavg(ibta,jbta,kbta,etav),tketen,recy_inj,cm0,eimask,out3d, 5,11,17,zf,eiris1,eiris2,eirisb,recy_tau)
      if( imoist.eq.1 )  &
      call     recy_tendencywe(recywe(1,1,1,qrecy),0 ,0 ,0 ,q3d(ib,jb,kb,nqv),timavg(ibta,jbta,kbta,qtav),qten(ib,jb,kb,nqv),recy_inj,cm0,eimask,out3d, 6,12,18,zh,eiris1,eiris2,eirisb,recy_tau)

    end subroutine do_eddy_recye

!-----------------------------------------------------------------------

    subroutine recy_tendencywe(recywe,is,js,ks,var  ,timavg,varten,recy_inj,cm0,eimask,out3d,o1,o2,o3,zz,tiris1,tiris2,tirisb,recy_tau)
    use input
    use constants, only : cmemin
    implicit none

    real, intent(in), dimension(irecywe,jrecywe,krecy) :: recywe
    integer, intent(in) :: is,js,ks,o1,o2,o3,tiris1,tiris2,tirisb
    real, intent(in   ), dimension(ib:ie+is,jb:je+js,kb:ke+ks) :: var
    real, intent(inout), dimension(ib:ie+is,jb:je+js,kb:ke+ks) :: varten
    real, intent(in),    dimension(ibta:ieta,jbta:jeta,kbta:keta) :: timavg
    integer, intent(inout), dimension(ib:ie,jb:je) :: recy_inj
    real, intent(in),    dimension(ib:ie,jb:je) :: cm0,eimask
    real, intent(inout) , dimension(ib3d:ie3d,jb3d:je3d,kb3d:ke3d,nout3d) :: out3d
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+ks) :: zz
    real, intent(in), dimension(ib:ie,jb:je) :: recy_tau

    integer :: i,j,k,ii
    real :: tem,tem2

    ! nudge perturbations:

      do k=1+ks,krecy
        tem = max( 0.0 , min( 1.0 , 1.0-(zz(1,1,k)-0.9*recy_depth)/(0.1*recy_depth)  )  )
        do j=1,nj+js
        do i=1,ni+is
        if( eimask(i,j).gt.0.1 )then
          ii = tirisb-1 + i - tiris1+1
!!!          out3d(i,j,k,o3) = varten(i,j,k)
!!!          varten(i,j,k) = varten(i,j,k)-tem*rts*( var(i,j,k)-recywe(ii,j,k) )
!!!          varten(i,j,k) = varten(i,j,k)-tem*rts*( (var(i,j,k)-timavg(i,j,k))-recywe(ii,j,k) )
                                      !!!     (  this is perturbarion  ) (  pert        )     !!!
          tem2 = (var(i,j,k)-timavg(i,j,k))
          varten(i,j,k) = varten(i,j,k)-(tem2-recywe(ii,j,k))*tem/recy_tau(i,j)
!!!          out3d(i,j,k,o1) = var(i,j,k)
!!!          out3d(i,j,k,o2) = timavg(i,j,k)
!!!          out3d(i,j,k,o3) = recywe(ii,j,k)
!!!          out3d(i,j,k,o3) = varten(i,j,k)-out3d(i,j,k,o3)
        endif
        enddo
        enddo
      enddo

    if( is.eq.0 .and. js.eq.0 .and. ks.eq.0 )then
      do j=1,nj+js
      do i=1,ni+is
        if( eimask(i,j).gt.0.1 ) recy_inj(i,j) = 1.0
      enddo
      enddo
    endif

    end subroutine recy_tendencywe

!-----------------------------------------------------------------------
#ifdef MPI

    subroutine collect_data_we( ircs, ircs1, irb,recywe,dum1,u3d,v3d,w3d,th3d,tke3d,q3d,timavg,recy_cap,cm0)

    use input, only : nodex,myid,myi,myj,etav,imoist,ib,ie,jb,je,kb,ke,nj,  &
                      ibt,iet,jbt,jet,kbt,ket,                              &
                      ibm,iem,jbm,jem,kbm,kem,numq,nqv,                     &
                      ibta,ieta,jbta,jeta,kbta,keta,ntavr,                  &
                      utav,vtav,wtav,ttav,etav,qtav
    use mpi

    implicit none

    integer, intent(in) :: ircs,ircs1,irb
    real, intent(inout), dimension(irecywe,jrecywe,krecy,nrecy) :: recywe
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th3d
    real, intent(in), dimension(ibt:iet,jbt:jet,kbt:ket) :: tke3d
    real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: q3d
    real, intent(in), dimension(ibta:ieta,jbta:jeta,kbta:keta,ntavr) :: timavg
    integer, intent(inout), dimension(ib:ie,jb:je) :: recy_cap
    real, intent(in), dimension(ib:ie,jb:je) :: cm0

    integer :: n,proc,ircst,irbt
    integer, dimension(mpi_status_size) :: status
    integer :: ierr

    !  MPI step 2: collect data (MPI only)
    !              only left-most processor collects data

        IF( myi.eq.1 )THEN

          ! I am left-most proc in this row:
          ! loop through all procs in this row:
          ! receive data, add to recywe arrays:
          ! ("t" means temporary)
          do n=2,nodex
            proc = myid + (n-1)
            ! ircst = width of data to receive
            call mpi_recv(ircst,1,MPI_INTEGER,proc,8001,MPI_COMM_WORLD,status,ierr)
            if( ircst.gt.0 )then
              ! irbt = starting point of data in the recycle array
              call mpi_recv(irbt,1,MPI_INTEGER,proc,8002,MPI_COMM_WORLD,status,ierr)
              call recv_recywe(ircst+1,nj  ,krecy  ,recywe(1,1,1,urecy),irbt,dum1(ib,jb,kb),8011,proc)
              call recv_recywe(ircst  ,nj+1,krecy  ,recywe(1,1,1,vrecy),irbt,dum1(ib,jb,kb),8012,proc)
              call recv_recywe(ircst  ,nj  ,krecy  ,recywe(1,1,1,wrecy),irbt,dum1(ib,jb,kb),8013,proc)
              call recv_recywe(ircst  ,nj  ,krecy  ,recywe(1,1,1,trecy),irbt,dum1(ib,jb,kb),8014,proc)
                if( etav.ge.1 )  &
              call recv_recywe(ircst  ,nj  ,krecy  ,recywe(1,1,1,erecy),irbt,dum1(ib,jb,kb),8015,proc)
                if( imoist.eq.1 )  &
              call recv_recywe(ircst  ,nj  ,krecy  ,recywe(1,1,1,qrecy),irbt,dum1(ib,jb,kb),8016,proc)
            endif
          enddo

        ELSE

          ! I am NOT left-most proc in this row:
          ! send my data to left-most proc (if applicable):
          proc = (myj-1)*nodex
          ! ircs = width of data to send
          call mpi_send(ircs,1,MPI_INTEGER,proc,8001,MPI_COMM_WORLD,ierr)
          if( ircs.gt.0 )then
            ! irb = starting point of data in the recycle array
            call mpi_send(irb,1,MPI_INTEGER,proc,8002,MPI_COMM_WORLD,ierr)
            call send_recywe(ircs+1,nj  ,krecy  ,recywe(1,1,1,urecy),1 ,0 ,0 ,u3d,  timavg(ibta,jbta,kbta,utav),dum1(ib,jb,kb),proc,8011,recy_cap,cm0,ircs1)
            call send_recywe(ircs  ,nj+1,krecy  ,recywe(1,1,1,vrecy),0 ,1 ,0 ,v3d,  timavg(ibta,jbta,kbta,vtav),dum1(ib,jb,kb),proc,8012,recy_cap,cm0,ircs1)
            call send_recywe(ircs  ,nj  ,krecy  ,recywe(1,1,1,wrecy),0 ,0 ,1 ,w3d,  timavg(ibta,jbta,kbta,wtav),dum1(ib,jb,kb),proc,8013,recy_cap,cm0,ircs1)
            call send_recywe(ircs  ,nj  ,krecy  ,recywe(1,1,1,trecy),0 ,0 ,0 ,th3d, timavg(ibta,jbta,kbta,ttav),dum1(ib,jb,kb),proc,8014,recy_cap,cm0,ircs1)
              if( etav.ge.1 )  &
            call send_recywe(ircs  ,nj  ,krecy  ,recywe(1,1,1,erecy),0 ,0 ,1 ,tke3d,timavg(ibta,jbta,kbta,etav),dum1(ib,jb,kb),proc,8015,recy_cap,cm0,ircs1)
              if( imoist.eq.1 )  &
            call send_recywe(ircs  ,nj  ,krecy  ,recywe(1,1,1,qrecy),0 ,0 ,0 ,q3d(ib,jb,kb,nqv),timavg(ibta,jbta,kbta,qtav),dum1(ib,jb,kb),proc,8016,recy_cap,cm0,ircs1)
          endif

        ENDIF

    end subroutine collect_data_we

!-----------------------------------------------------------------------

    subroutine distribute_data_we( iris, irisb,recywe,dum1)
    use input, only : nodex,myid,myi,myj,etav,imoist,ib,ie,jb,je,kb,ke,ni,nj,nk
    use mpi
    implicit none

    integer, intent(in) :: iris,irisb
    real, intent(inout), dimension(irecywe,jrecywe,krecy,nrecy) :: recywe
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1

    integer :: n,proc,irist,irisbt
    integer, dimension(mpi_status_size) :: status
    integer :: ierr

    !  MPI step 3: send data to injection zone (MPI only)
    !              west-most processor has all data; send it to procs that need it

        IF( myi.eq.1 )THEN

          ! I am west-most proc in this row:
          ! loop through all procs in this row:
          ! send data to procs in injection region:
          ! ("t" means temporary)
          do n=2,nodex
            proc = myid + (n-1)
            ! irist = width of data to receive
            call mpi_recv(irist,1,MPI_INTEGER,proc,8021,MPI_COMM_WORLD,status,ierr)
            if( irist.gt.0 )then
              ! irisbt = starting point of data in the recycle array
              call mpi_recv(irisbt,1,MPI_INTEGER,proc,8022,MPI_COMM_WORLD,status,ierr)
              call send_injwe(irist+1,nj  ,krecy  ,recywe(1,1,1,urecy),irisbt,dum1(ib,jb,kb),8031,proc)
              call send_injwe(irist  ,nj+1,krecy  ,recywe(1,1,1,vrecy),irisbt,dum1(ib,jb,kb),8032,proc)
              call send_injwe(irist  ,nj  ,krecy  ,recywe(1,1,1,wrecy),irisbt,dum1(ib,jb,kb),8033,proc)
              call send_injwe(irist  ,nj  ,krecy  ,recywe(1,1,1,trecy),irisbt,dum1(ib,jb,kb),8034,proc)
                if( etav.ge.1 )  &
              call send_injwe(irist  ,nj  ,krecy  ,recywe(1,1,1,erecy),irisbt,dum1(ib,jb,kb),8035,proc)
                if( imoist.eq.1 )  &
              call send_injwe(irist  ,nj  ,krecy  ,recywe(1,1,1,qrecy),irisbt,dum1(ib,jb,kb),8036,proc)
            endif
          enddo

        ELSE

          ! receive from west-most proc (if applicable):
          proc = (myj-1)*nodex
          ! iris = width of data to send
          call mpi_send(iris,1,MPI_INTEGER,proc,8021,MPI_COMM_WORLD,ierr)
          if( iris.gt.0 )then
            ! irisb = starting point of data in the recycle array
            call mpi_send(irisb,1,MPI_INTEGER,proc,8022,MPI_COMM_WORLD,ierr)
            call recv_injwe(iris+1,nj  ,krecy  ,recywe(1,1,1,urecy),proc,8031,dum1(ib,jb,kb),irisb)
            call recv_injwe(iris  ,nj+1,krecy  ,recywe(1,1,1,vrecy),proc,8032,dum1(ib,jb,kb),irisb)
            call recv_injwe(iris  ,nj  ,krecy  ,recywe(1,1,1,wrecy),proc,8033,dum1(ib,jb,kb),irisb)
            call recv_injwe(iris  ,nj  ,krecy  ,recywe(1,1,1,trecy),proc,8034,dum1(ib,jb,kb),irisb)
              if( etav.ge.1 )  &
            call recv_injwe(iris  ,nj  ,krecy  ,recywe(1,1,1,erecy),proc,8035,dum1(ib,jb,kb),irisb)
              if( imoist.eq.1 )  &
            call recv_injwe(iris  ,nj  ,krecy  ,recywe(1,1,1,qrecy),proc,8036,dum1(ib,jb,kb),irisb)
          endif

        ENDIF

    end subroutine distribute_data_we

!-----------------------------------------------------------------------

    ! send data from capture zone:
    subroutine   send_recywe(numi  ,numj,numk   , recywe,is,js,ks,var,timavg,dum,proc,tag,recy_cap,cm0,tircs1)
    use input
    use constants, only : cmemin
    use mpi
    implicit none

    integer, intent(in) :: numi,numj,numk,is,js,ks,proc,tag,tircs1
    real, intent(inout), dimension(irecywe,jrecywe,krecy) :: recywe
    real, intent(in), dimension(ib:ie+is,jb:je+js,kb:ke+ks) :: var
    real, intent(in), dimension(ibta:ieta,jbta:jeta,kbta:keta) :: timavg
    real, intent(inout), dimension(numi,numj,numk) :: dum
    integer, intent(inout), dimension(ib:ie,jb:je) :: recy_cap
    real, intent(in),    dimension(ib:ie,jb:je) :: cm0

    integer :: i,j,k,ierr

    do k=1,numk
    do j=1,numj
    do i=1,numi
      dum(i,j,k) = var(tircs1-1+i,j,k)-timavg(tircs1-1+i,j,k)
    enddo
    enddo
    enddo

    ! comp9 !
    if( is.eq.0 .and. js.eq.0 .and. ks.eq.1 )then
      do j=1,numj
      do i=1,numi
        if( cm0(tircs1-1+i,j).gt.cmemin ) recy_cap(tircs1-1+i,j) = 1.0
      enddo
      enddo
    endif

    call mpi_send(dum,numi*numj*numk,MPI_REAL,proc,tag,MPI_COMM_WORLD,ierr)

    end subroutine send_recywe

!-----------------------------------------------------------------------

    ! p0, recv data from capture zone:
    subroutine     recv_recywe(numi,numj,numk   , recywe,irbt,dum           ,tag,proc)
    use input
    use mpi
    implicit none

    integer, intent(in) :: numi,numj,numk,irbt,tag,proc
    real, intent(inout), dimension(irecywe,jrecywe,krecy) :: recywe
    real, intent(inout), dimension(numi,numj,numk) :: dum

    integer :: i,j,k,ierr
    integer, dimension(mpi_status_size) :: status

    call mpi_recv(dum,numi*numj*numk,MPI_REAL,proc,tag,MPI_COMM_WORLD,status,ierr)

    do k=1,numk
    do j=1,numj
    do i=1,numi
      recywe(irbt-1+i,j,k) = dum(i,j,k)
    enddo
    enddo
    enddo

    end subroutine recv_recywe

!-----------------------------------------------------------------------

    ! recv data for injection zone:
    subroutine   recv_injwe(numi  ,numj,numk   , recywe,proc,tag,dum,tirisb)
    use input
    use mpi
    implicit none

    integer, intent(in) :: numi,numj,numk,proc,tag,tirisb
    real, intent(inout), dimension(irecywe,jrecywe,krecy) :: recywe
    real, intent(inout), dimension(numi,numj,numk) :: dum

    integer :: i,j,k,ierr
    integer, dimension(mpi_status_size) :: status

    call mpi_recv(dum,numi*numj*numk,MPI_REAL,proc,tag,MPI_COMM_WORLD,status,ierr)

    do k=1,numk
    do j=1,numj
    do i=1,numi
      recywe(tirisb-1+i,j,k) = dum(i,j,k)
    enddo
    enddo
    enddo

    end subroutine recv_injwe

!-----------------------------------------------------------------------

    ! p0, send data to injection zone:
    subroutine     send_injwe(numi   ,numj,numk   , recywe,irisbt,dum,tag,proc)
    use input
    use mpi
    implicit none

    integer, intent(in) :: numi,numj,numk,irisbt,tag,proc
    real, intent(inout), dimension(irecywe,jrecywe,krecy) :: recywe
    real, intent(inout), dimension(numi,numj,numk) :: dum

    integer :: i,j,k,ierr


    do k=1,numk
    do j=1,numj
    do i=1,numi
      dum(i,j,k) = recywe(irisbt-1+i,j,k)
    enddo
    enddo
    enddo

    call mpi_send(dum,numi*numj*numk,MPI_REAL,proc,tag,MPI_COMM_WORLD,ierr)

    end subroutine send_injwe

#endif
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!   Eddy recycler on south side of domain:

    subroutine do_eddy_recys(dt,xh,xf,yh,yf,zh,zf,dum1,dum2,cm0,eimask,  &
                             rmh,u3d,v3d,w3d,th3d,q3d,tke3d,            &
                             uten1,vten1,wten1,thten1,qten,tketen,      &
                             recysn,out3d,recy_cap,recy_inj,recy_wsp,recy_tau,timavg,adtlast,tscale)

    use input
    use constants, only : cmemin

      implicit none

      real, intent(in) :: dt
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(ib:ie+1) :: xf
      real, intent(in), dimension(jb:je) :: yh
      real, intent(in), dimension(jb:je+1) :: yf
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh,rmh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1,dum2
      real, intent(in), dimension(ib:ie,jb:je) :: cm0,eimask
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th3d
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: q3d
      real, intent(in), dimension(ibt:iet,jbt:jet,kbt:ket) :: tke3d
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: uten1
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: vten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: thten1
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qten
      real, intent(inout), dimension(ibt:iet,jbt:jet,kbt:ket) :: tketen
      real, intent(inout), dimension(irecysn,jrecysn,krecy,nrecy) :: recysn
      real, intent(inout) , dimension(ib3d:ie3d,jb3d:je3d,kb3d:ke3d,nout3d) :: out3d
      integer, intent(inout), dimension(ib:ie,jb:je) :: recy_cap,recy_inj
      real, intent(inout), dimension(ib:ie,jb:je) :: recy_wsp,recy_tau
      real, intent(in), dimension(ibta:ieta,jbta:jeta,kbta:keta,ntavr) :: timavg
      double precision, intent(in) :: adtlast
      real, intent(in) :: tscale

      integer :: i,j,k,n,nn,jj,proc,jrcst,jrbt,jrist,jrisbt
      real :: tem
      double precision :: vavg

    !---------------------------------------------------------------------------
    !  step 1: populate recysn arrays (data to be recycled)

#ifndef MPI
          ! single-proc, shared memory:

          do k=1,krecy
          do j=sjrc1,sjrc2
            jj = j-sjrc1+1
          do i=1,ni+1
            recysn(i,jj,k,urecy) = u3d(i,j,k)-timavg(i,j,k,utav)
          enddo
          enddo
          enddo

          do k=1,krecy
          do j=sjrcs1,sjrcs2+1
            jj = j-sjrcs1+1
          do i=1,ni
            recysn(i,jj,k,vrecy) = v3d(i,j,k)-timavg(i,j,k,vtav)
          enddo
          enddo
          enddo
  ! comp1b !

          do k=1,krecy
          do j=sjrc1,sjrc2
            jj = j-sjrc1+1
          do i=1,ni
            recysn(i,jj,k,wrecy) = w3d(i,j,k)-timavg(i,j,k,wtav)
            recysn(i,jj,k,trecy) = th3d(i,j,k)-timavg(i,j,k,ttav)
          enddo
          enddo
          enddo

          ! diagnostic:
          do j=sjrc1,sjrc2
          do i=1,ni
            if( cm0(i,j).gt.cmemin )  &
            recy_cap(i,j) = 1.0
          enddo
          enddo

          if( imoist.eq.1 )then
            do k=1,krecy
            do j=sjrc1,sjrc2
              jj = j-sjrc1+1
            do i=1,ni
              recysn(i,jj,k,qrecy) = q3d(i,j,k,nqv)-timavg(i,j,k,qtav)
            enddo
            enddo
            enddo
          endif

          if( etav.ge.1 )then
            do k=2,krecy
            do j=sjrc1,sjrc2
              jj = j-sjrc1+1
            do i=1,ni
              recysn(i,jj,k,erecy) = tke3d(i,j,k)-timavg(i,j,k,etav)
            enddo
            enddo
            enddo
          endif

#else
    !---------------------------------------------------------------------------
    !  MPI step 1: if west-most proc already owns some data

        IF( myj.eq.1 )THEN

          if( sjrb.ge.1 )then
            do k=1,krecy
            do j=sjrcs1,sjrcs2
              jj = sjrb + (j-sjrcs1)
            do i=1,ni+1
              recysn(i,jj,k,urecy) = u3d(i,j,k)-timavg(i,j,k,utav)
            enddo
            enddo
            enddo

            do k=1,krecy
            do j=sjrcs1,sjrcs2+1
              jj = sjrb + (j-sjrcs1)
            do i=1,ni
              recysn(i,jj,k,vrecy) = v3d(i,j,k)-timavg(i,j,k,vtav)
            enddo
            enddo
            enddo
  ! comp2b !

            do k=1,krecy
            do j=sjrcs1,sjrcs2
              jj = sjrb + (j-sjrcs1)
            do i=1,ni
              recysn(i,jj,k,wrecy) = w3d(i,j,k)-timavg(i,j,k,wtav)
              recysn(i,jj,k,trecy) = th3d(i,j,k)-timavg(i,j,k,ttav)
            enddo
            enddo
            enddo

            ! diagnostic:
            do j=sjrcs1,sjrcs2
            do i=1,ni
              if( cm0(i,j).gt.cmemin )  &
              recy_cap(i,j) = 1.0
            enddo
            enddo

  ! comp3b !
            if( imoist.eq.1 )then
              do k=1,krecy
              do j=sjrcs1,sjrcs2
                jj = sjrb + (j-sjrcs1)
              do i=1,ni
                recysn(i,jj,k,qrecy) = q3d(i,j,k,nqv)-timavg(i,j,k,qtav)
              enddo
              enddo
              enddo
            endif

            if( etav.ge.1 )then
              do k=1,krecy
              do j=sjrcs1,sjrcs2
                jj = sjrb + (j-sjrcs1)
              do i=1,ni
                recysn(i,jj,k,erecy) = tke3d(i,j,k)-timavg(i,j,k,etav)
              enddo
              enddo
              enddo
            endif

          endif

        ENDIF

    !---------------------------------------------------------------------------

      call     collect_data_sn(sjrcs,sjrcs1,sjrb,recysn,dum1,u3d,v3d,w3d,th3d,tke3d,q3d,timavg,recy_cap,cm0)

      call     distribute_data_sn(sjris,sjrisb,recysn,dum1)

      !  end MPI section
      !-------------------------------------------------------------------------
#endif


      !-------------------------------------------------------------------------
      !  get tau (nudging timescale):

      tem = dz/(zf(1,1,krecy+1)-zf(1,1,1))

      do j=0,nj+1
      do i=0,ni+1
        if( eimask(i,j).gt.0.1 .or. eimask(i-1,j).gt.0.1 .or. eimask(i,j-1).gt.0.1    &
                               .or. eimask(i+1,j).gt.0.1 .or. eimask(i,j+1).gt.0.1 )then
  ! comp6b !
          vavg = 0.0d0
          do k=1,krecy
            vavg = vavg + 0.5*(timavg(i,j,k,vtav)+timavg(i,j+1,k,vtav))*rmh(i,j,k)
          enddo
          vavg = vavg*tem
          recy_wsp(i,j) = vavg
          if( vavg.lt. velmin )then
            recy_tau(i,j) = taumax
          elseif( vavg.gt. velmax )then
            recy_tau(i,j) = tscale
          else
            recy_tau(i,j) = taumax + (tscale-taumax)*(vavg-  velmin )/(  velmax -  velmin )
          endif
        endif
      enddo
      enddo

    do j=1,nj+1
    do i=1,ni+1
      ! interpolate to u points (store in dum2 k=1):
      dum2(i,j,1) = 0.5*(recy_tau(i,j)+recy_tau(i-1,j))
      ! interpolate to v points (store in dum2 k=2):
      dum2(i,j,2) = 0.5*(recy_tau(i,j)+recy_tau(i,j-1))
    enddo
    enddo

      !-------------------------------------------------------------------------
      ! get recycle tendencies:

    do j=0,nj+2
    do i=0,ni+2
      dum2(i,j,3) = 0.5*(cm0(i,j)+cm0(i-1,j))
      dum2(i,j,4) = 0.5*(cm0(i,j)+cm0(i,j-1))
      dum2(i,j,5) = 0.5*(eimask(i,j)+eimask(i-1,j))
      dum2(i,j,6) = 0.5*(eimask(i,j)+eimask(i,j-1))
    enddo
    enddo

  ! comp8b !
      call     recy_tendencysn(recysn(1,1,1,urecy),1 ,0 ,0 ,u3d  ,timavg(ibta,jbta,kbta,utav),uten1 ,recy_inj,dum2(ib,jb,3),dum2(ib,jb,5),out3d, 1, 7,13,zh,sjris1,sjris2,sjrisb,dum2(ib,jb,1))
      call     recy_tendencysn(recysn(1,1,1,vrecy),0 ,1 ,0 ,v3d  ,timavg(ibta,jbta,kbta,vtav),vten1 ,recy_inj,dum2(ib,jb,4),dum2(ib,jb,6),out3d, 2, 8,14,zh,sjris1,sjris2,sjrisb,dum2(ib,jb,2))
      call     recy_tendencysn(recysn(1,1,1,wrecy),0 ,0 ,1 ,w3d  ,timavg(ibta,jbta,kbta,wtav),wten1 ,recy_inj,cm0,eimask,out3d, 3, 9,15,zf,sjris1,sjris2,sjrisb,recy_tau)
      call     recy_tendencysn(recysn(1,1,1,trecy),0 ,0 ,0 ,th3d ,timavg(ibta,jbta,kbta,ttav),thten1,recy_inj,cm0,eimask,out3d, 4,10,16,zh,sjris1,sjris2,sjrisb,recy_tau)
      if( etav.ge.1 )  &
      call     recy_tendencysn(recysn(1,1,1,erecy),0 ,0 ,1 ,tke3d,timavg(ibta,jbta,kbta,etav),tketen,recy_inj,cm0,eimask,out3d, 5,11,17,zf,sjris1,sjris2,sjrisb,recy_tau)
      if( imoist.eq.1 )  &
      call     recy_tendencysn(recysn(1,1,1,qrecy),0 ,0 ,0 ,q3d(ib,jb,kb,nqv),timavg(ibta,jbta,kbta,qtav),qten(ib,jb,kb,nqv),recy_inj,cm0,eimask,out3d, 6,12,18,zh,sjris1,sjris2,sjrisb,recy_tau)

    end subroutine do_eddy_recys

!-----------------------------------------------------------------------
!   Eddy recycler on north side of domain:

    subroutine do_eddy_recyn(dt,xh,xf,yh,yf,zh,zf,dum1,dum2,cm0,eimask,  &
                             rmh,u3d,v3d,w3d,th3d,q3d,tke3d,            &
                             uten1,vten1,wten1,thten1,qten,tketen,      &
                             recysn,out3d,recy_cap,recy_inj,recy_wsp,recy_tau,timavg,adtlast,tscale)

    use input
    use constants, only : cmemin

      implicit none

      real, intent(in) :: dt
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(ib:ie+1) :: xf
      real, intent(in), dimension(jb:je) :: yh
      real, intent(in), dimension(jb:je+1) :: yf
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh,rmh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1,dum2
      real, intent(in), dimension(ib:ie,jb:je) :: cm0,eimask
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th3d
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: q3d
      real, intent(in), dimension(ibt:iet,jbt:jet,kbt:ket) :: tke3d
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: uten1
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: vten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: thten1
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qten
      real, intent(inout), dimension(ibt:iet,jbt:jet,kbt:ket) :: tketen
      real, intent(inout), dimension(irecysn,jrecysn,krecy,nrecy) :: recysn
      real, intent(inout) , dimension(ib3d:ie3d,jb3d:je3d,kb3d:ke3d,nout3d) :: out3d
      integer, intent(inout), dimension(ib:ie,jb:je) :: recy_cap,recy_inj
      real, intent(inout), dimension(ib:ie,jb:je) :: recy_wsp,recy_tau
      real, intent(in), dimension(ibta:ieta,jbta:jeta,kbta:keta,ntavr) :: timavg
      double precision, intent(in) :: adtlast
      real, intent(in) :: tscale

      integer :: i,j,k,n,nn,jj,proc,jrcst,jrbt,jrist,jrisbt
      real :: tem
      double precision :: vavg

    !---------------------------------------------------------------------------
    !  step 1: populate recysn arrays (data to be recycled)

#ifndef MPI
          ! single-proc, shared memory:

          do k=1,krecy
          do j=njrc1,njrc2
            jj = j-njrc1+1
          do i=1,ni+1
            recysn(i,jj,k,urecy) = u3d(i,j,k)-timavg(i,j,k,utav)
          enddo
          enddo
          enddo

          do k=1,krecy
          do j=njrcs1,njrcs2+1
            jj = j-njrcs1+1
          do i=1,ni
            recysn(i,jj,k,vrecy) = v3d(i,j,k)-timavg(i,j,k,vtav)
          enddo
          enddo
          enddo
  ! comp1b !

          do k=1,krecy
          do j=njrc1,njrc2
            jj = j-njrc1+1
          do i=1,ni
            recysn(i,jj,k,wrecy) = w3d(i,j,k)-timavg(i,j,k,wtav)
            recysn(i,jj,k,trecy) = th3d(i,j,k)-timavg(i,j,k,ttav)
          enddo
          enddo
          enddo

          ! diagnostic:
          do j=njrc1,njrc2
          do i=1,ni
            if( cm0(i,j).gt.cmemin )  &
            recy_cap(i,j) = 1.0
          enddo
          enddo

          if( imoist.eq.1 )then
            do k=1,krecy
            do j=njrc1,njrc2
              jj = j-njrc1+1
            do i=1,ni
              recysn(i,jj,k,qrecy) = q3d(i,j,k,nqv)-timavg(i,j,k,qtav)
            enddo
            enddo
            enddo
          endif

          if( etav.ge.1 )then
            do k=2,krecy
            do j=njrc1,njrc2
              jj = j-njrc1+1
            do i=1,ni
              recysn(i,jj,k,erecy) = tke3d(i,j,k)-timavg(i,j,k,etav)
            enddo
            enddo
            enddo
          endif

#else
    !---------------------------------------------------------------------------
    !  MPI step 1: if west-most proc already owns some data

        IF( myj.eq.1 )THEN

          if( njrb.ge.1 )then
            do k=1,krecy
            do j=njrcs1,njrcs2
              jj = njrb + (j-njrcs1)
            do i=1,ni+1
              recysn(i,jj,k,urecy) = u3d(i,j,k)-timavg(i,j,k,utav)
            enddo
            enddo
            enddo

            do k=1,krecy
            do j=njrcs1,njrcs2+1
              jj = njrb + (j-njrcs1)
            do i=1,ni
              recysn(i,jj,k,vrecy) = v3d(i,j,k)-timavg(i,j,k,vtav)
            enddo
            enddo
            enddo
  ! comp2b !

            do k=1,krecy
            do j=njrcs1,njrcs2
              jj = njrb + (j-njrcs1)
            do i=1,ni
              recysn(i,jj,k,wrecy) = w3d(i,j,k)-timavg(i,j,k,wtav)
              recysn(i,jj,k,trecy) = th3d(i,j,k)-timavg(i,j,k,ttav)
            enddo
            enddo
            enddo

            ! diagnostic:
            do j=njrcs1,njrcs2
            do i=1,ni
              if( cm0(i,j).gt.cmemin )  &
              recy_cap(i,j) = 1.0
            enddo
            enddo

  ! comp3b !
            if( imoist.eq.1 )then
              do k=1,krecy
              do j=njrcs1,njrcs2
                jj = njrb + (j-njrcs1)
              do i=1,ni
                recysn(i,jj,k,qrecy) = q3d(i,j,k,nqv)-timavg(i,j,k,qtav)
              enddo
              enddo
              enddo
            endif

            if( etav.ge.1 )then
              do k=1,krecy
              do j=njrcs1,njrcs2
                jj = njrb + (j-njrcs1)
              do i=1,ni
                recysn(i,jj,k,erecy) = tke3d(i,j,k)-timavg(i,j,k,etav)
              enddo
              enddo
              enddo
            endif

          endif

        ENDIF

    !---------------------------------------------------------------------------

      call     collect_data_sn(njrcs,njrcs1,njrb,recysn,dum1,u3d,v3d,w3d,th3d,tke3d,q3d,timavg,recy_cap,cm0)

      call     distribute_data_sn(njris,njrisb,recysn,dum1)

      !  end MPI section
      !-------------------------------------------------------------------------
#endif


      !-------------------------------------------------------------------------
      !  get tau (nudging timescale):

      tem = dz/(zf(1,1,krecy+1)-zf(1,1,1))

      do j=0,nj+1
      do i=0,ni+1
        if( eimask(i,j).gt.0.1 .or. eimask(i-1,j).gt.0.1 .or. eimask(i,j-1).gt.0.1    &
                               .or. eimask(i+1,j).gt.0.1 .or. eimask(i,j+1).gt.0.1 )then
  ! comp6b !
          vavg = 0.0d0
          do k=1,krecy
            vavg = vavg + 0.5*(timavg(i,j,k,vtav)+timavg(i,j+1,k,vtav))*rmh(i,j,k)
          enddo
          vavg = vavg*tem
          recy_wsp(i,j) = vavg
          if( vavg.gt.-velmin )then
            recy_tau(i,j) = taumax
          elseif( vavg.lt.-velmax )then
            recy_tau(i,j) = tscale
          else
            recy_tau(i,j) = taumax + (tscale-taumax)*(vavg-(-velmin))/((-velmax)-(-velmin))
          endif
        endif
      enddo
      enddo

    do j=1,nj+1
    do i=1,ni+1
      ! interpolate to u points (store in dum2 k=1):
      dum2(i,j,1) = 0.5*(recy_tau(i,j)+recy_tau(i-1,j))
      ! interpolate to v points (store in dum2 k=2):
      dum2(i,j,2) = 0.5*(recy_tau(i,j)+recy_tau(i,j-1))
    enddo
    enddo

      !-------------------------------------------------------------------------
      ! get recycle tendencies:

    do j=0,nj+2
    do i=0,ni+2
      dum2(i,j,3) = 0.5*(cm0(i,j)+cm0(i-1,j))
      dum2(i,j,4) = 0.5*(cm0(i,j)+cm0(i,j-1))
      dum2(i,j,5) = 0.5*(eimask(i,j)+eimask(i-1,j))
      dum2(i,j,6) = 0.5*(eimask(i,j)+eimask(i,j-1))
    enddo
    enddo

  ! comp8b !
      call     recy_tendencysn(recysn(1,1,1,urecy),1 ,0 ,0 ,u3d  ,timavg(ibta,jbta,kbta,utav),uten1 ,recy_inj,dum2(ib,jb,3),dum2(ib,jb,5),out3d, 1, 7,13,zh,njris1,njris2,njrisb,dum2(ib,jb,1))
      call     recy_tendencysn(recysn(1,1,1,vrecy),0 ,1 ,0 ,v3d  ,timavg(ibta,jbta,kbta,vtav),vten1 ,recy_inj,dum2(ib,jb,4),dum2(ib,jb,6),out3d, 2, 8,14,zh,njris1,njris2,njrisb,dum2(ib,jb,2))
      call     recy_tendencysn(recysn(1,1,1,wrecy),0 ,0 ,1 ,w3d  ,timavg(ibta,jbta,kbta,wtav),wten1 ,recy_inj,cm0,eimask,out3d, 3, 9,15,zf,njris1,njris2,njrisb,recy_tau)
      call     recy_tendencysn(recysn(1,1,1,trecy),0 ,0 ,0 ,th3d ,timavg(ibta,jbta,kbta,ttav),thten1,recy_inj,cm0,eimask,out3d, 4,10,16,zh,njris1,njris2,njrisb,recy_tau)
      if( etav.ge.1 )  &
      call     recy_tendencysn(recysn(1,1,1,erecy),0 ,0 ,1 ,tke3d,timavg(ibta,jbta,kbta,etav),tketen,recy_inj,cm0,eimask,out3d, 5,11,17,zf,njris1,njris2,njrisb,recy_tau)
      if( imoist.eq.1 )  &
      call     recy_tendencysn(recysn(1,1,1,qrecy),0 ,0 ,0 ,q3d(ib,jb,kb,nqv),timavg(ibta,jbta,kbta,qtav),qten(ib,jb,kb,nqv),recy_inj,cm0,eimask,out3d, 6,12,18,zh,njris1,njris2,njrisb,recy_tau)

    end subroutine do_eddy_recyn

!-----------------------------------------------------------------------

    subroutine recy_tendencysn(recysn,is,js,ks,var  ,timavg,varten,recy_inj,cm0,eimask,out3d,o1,o2,o3,zz,tjris1,tjris2,tjrisb,recy_tau)
    use input
    use constants, only : cmemin
    implicit none

    real, intent(in), dimension(irecysn,jrecysn,krecy) :: recysn
    integer, intent(in) :: is,js,ks,o1,o2,o3,tjris1,tjris2,tjrisb
    real, intent(in   ), dimension(ib:ie+is,jb:je+js,kb:ke+ks) :: var
    real, intent(inout), dimension(ib:ie+is,jb:je+js,kb:ke+ks) :: varten
    real, intent(in),    dimension(ibta:ieta,jbta:jeta,kbta:keta) :: timavg
    integer, intent(inout), dimension(ib:ie,jb:je) :: recy_inj
    real, intent(in),    dimension(ib:ie,jb:je) :: cm0,eimask
    real, intent(inout) , dimension(ib3d:ie3d,jb3d:je3d,kb3d:ke3d,nout3d) :: out3d
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+ks) :: zz
    real, intent(in), dimension(ib:ie,jb:je) :: recy_tau

    integer :: i,j,k,jj
    real :: tem,tem2

    ! nudge perturbations:

      do k=1+ks,krecy
        tem = max( 0.0 , min( 1.0 , 1.0-(zz(1,1,k)-0.9*recy_depth)/(0.1*recy_depth)  )  )
        do j=1,nj+js
          jj = tjrisb-1 + j - tjris1+1
        do i=1,ni+is
        if( eimask(i,j).gt.0.1 )then
!!!          out3d(i,j,k,o3) = varten(i,j,k)
!!!          varten(i,j,k) = varten(i,j,k)-tem*rts*( var(i,j,k)-recysn(i,jj,k) )
!!!          varten(i,j,k) = varten(i,j,k)-tem*rts*( (var(i,j,k)-timavg(i,j,k))-recysn(i,jj,k) )
                                      !!!     (  this is perturbarion  ) (  pert        )     !!!
          tem2 = (var(i,j,k)-timavg(i,j,k))
          varten(i,j,k) = varten(i,j,k)-(tem2-recysn(i,jj,k))*tem/recy_tau(i,j)
!!!          out3d(i,j,k,o1) = var(i,j,k)
!!!          out3d(i,j,k,o2) = timavg(i,j,k)
!!!          out3d(i,j,k,o3) = recysn(i,jj,k)
!!!          out3d(i,j,k,o3) = varten(i,j,k)-out3d(i,j,k,o3)
        endif
        enddo
        enddo
      enddo

    if( is.eq.0 .and. js.eq.0 .and. ks.eq.0 )then
      do j=1,nj+js
      do i=1,ni+is
        if( eimask(i,j).gt.0.1 ) recy_inj(i,j) = 1.0
      enddo
      enddo
    endif

    end subroutine recy_tendencysn

!-----------------------------------------------------------------------
#ifdef MPI

    subroutine collect_data_sn( jrcs, jrcs1, jrb,recysn,dum1,u3d,v3d,w3d,th3d,tke3d,q3d,timavg,recy_cap,cm0)

    use input, only : nodex,nodey,myid,myi,myj,etav,imoist,ib,ie,jb,je,kb,ke,ni,  &
                      ibt,iet,jbt,jet,kbt,ket,                              &
                      ibm,iem,jbm,jem,kbm,kem,numq,nqv,                     &
                      ibta,ieta,jbta,jeta,kbta,keta,ntavr,                  &
                      utav,vtav,wtav,ttav,etav,qtav
    use mpi

    implicit none

    integer, intent(in) :: jrcs,jrcs1,jrb
    real, intent(inout), dimension(irecysn,jrecysn,krecy,nrecy) :: recysn
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th3d
    real, intent(in), dimension(ibt:iet,jbt:jet,kbt:ket) :: tke3d
    real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: q3d
    real, intent(in), dimension(ibta:ieta,jbta:jeta,kbta:keta,ntavr) :: timavg
    integer, intent(inout), dimension(ib:ie,jb:je) :: recy_cap
    real, intent(in), dimension(ib:ie,jb:je) :: cm0

    integer :: n,proc,jrcst,jrbt
    integer, dimension(mpi_status_size) :: status
    integer :: ierr

    !  MPI step 2: collect data (MPI only)
    !              only left-most processor collects data

        IF( myj.eq.1 )THEN

          ! south-most processor receives data, collects, then sends
          ! I am south-most proc in this column:
          ! loop through all procs in this column:
          ! receive data, add to recysn arrays:
          do n=2,nodey
            proc = myid + (n-1)*nodex
            ! jrcst = width of data to receive
            call mpi_recv(jrcst,1,MPI_INTEGER,proc,8301,MPI_COMM_WORLD,status,ierr)
            if( jrcst.gt.0 )then
              ! jrbt = starting point of data in the recycle array
              call mpi_recv(jrbt,1,MPI_INTEGER,proc,8302,MPI_COMM_WORLD,status,ierr)
              call recv_recysn(ni+1,jrcst  ,krecy  ,recysn(1,1,1,urecy),jrbt,dum1(ib,jb,kb),8312,proc)
              call recv_recysn(ni  ,jrcst+1,krecy  ,recysn(1,1,1,vrecy),jrbt,dum1(ib,jb,kb),8311,proc)
              call recv_recysn(ni  ,jrcst  ,krecy  ,recysn(1,1,1,wrecy),jrbt,dum1(ib,jb,kb),8313,proc)
              call recv_recysn(ni  ,jrcst  ,krecy  ,recysn(1,1,1,trecy),jrbt,dum1(ib,jb,kb),8314,proc)
                if( etav.ge.1 )  &
              call recv_recysn(ni  ,jrcst  ,krecy  ,recysn(1,1,1,erecy),jrbt,dum1(ib,jb,kb),8315,proc)
                if( imoist.eq.1 )  &
              call recv_recysn(ni  ,jrcst  ,krecy  ,recysn(1,1,1,qrecy),jrbt,dum1(ib,jb,kb),8316,proc)
            endif
          enddo

  ! comp4b !
        ELSE

          ! I am NOT south-most proc in this column: 
          ! send my data to south-most proc (if applicable):
          proc = (myi-1)
          ! jrcs = width of data to send
          call mpi_send(jrcs,1,MPI_INTEGER,proc,8301,MPI_COMM_WORLD,ierr)
          if( jrcs.gt.0 )then
            ! jrb = starting point of data in the recycle array
            call mpi_send(jrb,1,MPI_INTEGER,proc,8302,MPI_COMM_WORLD,ierr)
            call send_recysn(ni+1,jrcs  ,krecy  ,recysn(1,1,1,urecy),1 ,0 ,0 ,u3d,  timavg(ibta,jbta,kbta,utav),dum1(ib,jb,kb),proc,8312,recy_cap,cm0,jrcs1)
            call send_recysn(ni  ,jrcs+1,krecy  ,recysn(1,1,1,vrecy),0 ,1 ,0 ,v3d,  timavg(ibta,jbta,kbta,vtav),dum1(ib,jb,kb),proc,8311,recy_cap,cm0,jrcs1)
            call send_recysn(ni  ,jrcs  ,krecy  ,recysn(1,1,1,wrecy),0 ,0 ,1 ,w3d,  timavg(ibta,jbta,kbta,wtav),dum1(ib,jb,kb),proc,8313,recy_cap,cm0,jrcs1)
            call send_recysn(ni  ,jrcs  ,krecy  ,recysn(1,1,1,trecy),0 ,0 ,0 ,th3d, timavg(ibta,jbta,kbta,ttav),dum1(ib,jb,kb),proc,8314,recy_cap,cm0,jrcs1)
              if( etav.ge.1 )  &
            call send_recysn(ni  ,jrcs  ,krecy  ,recysn(1,1,1,erecy),0 ,0 ,1 ,tke3d,timavg(ibta,jbta,kbta,etav),dum1(ib,jb,kb),proc,8315,recy_cap,cm0,jrcs1)
              if( imoist.eq.1 )  &
            call send_recysn(ni  ,jrcs  ,krecy  ,recysn(1,1,1,qrecy),0 ,0 ,0 ,q3d(ib,jb,kb,nqv),timavg(ibta,jbta,kbta,qtav),dum1(ib,jb,kb),proc,8316,recy_cap,cm0,jrcs1)
          endif

        ENDIF

    end subroutine collect_data_sn

!-----------------------------------------------------------------------

    subroutine distribute_data_sn( jris, jrisb,recysn,dum1)

    use input, only : nodex,nodey,myid,myi,myj,etav,imoist,ib,ie,jb,je,kb,ke,ni,nj,nk
    use mpi

    implicit none

    integer, intent(in) :: jris,jrisb
    real, intent(inout), dimension(irecysn,jrecysn,krecy,nrecy) :: recysn
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1

    integer :: n,proc,jrist,jrisbt
    integer, dimension(mpi_status_size) :: status
    integer :: ierr

    !  MPI step 3: send data to injection zone (MPI only)
    !              south-most processor has all data; send it to procs that need it

        IF( myj.eq.1 )THEN

          ! I am south-most proc in this column:
          ! loop through all procs in this column:
          ! send data to procs in injection region:
          ! ("t" means temporary)
          do n=2,nodey
            proc = myid + (n-1)*nodex
            ! jrist = width of data to receive
            call mpi_recv(jrist,1,MPI_INTEGER,proc,8321,MPI_COMM_WORLD,status,ierr)
            if( jrist.gt.0 )then
              ! jrisbt = starting point of data in the recycle array
              call mpi_recv(jrisbt,1,MPI_INTEGER,proc,8322,MPI_COMM_WORLD,status,ierr)
              call send_injsn(ni+1,jrist  ,krecy  ,recysn(1,1,1,urecy),jrisbt,dum1(ib,jb,kb),8332,proc)
              call send_injsn(ni  ,jrist+1,krecy  ,recysn(1,1,1,vrecy),jrisbt,dum1(ib,jb,kb),8331,proc)
              call send_injsn(ni  ,jrist  ,krecy  ,recysn(1,1,1,wrecy),jrisbt,dum1(ib,jb,kb),8333,proc)
              call send_injsn(ni  ,jrist  ,krecy  ,recysn(1,1,1,trecy),jrisbt,dum1(ib,jb,kb),8334,proc)
                if( etav.ge.1 )  &
              call send_injsn(ni  ,jrist  ,krecy  ,recysn(1,1,1,erecy),jrisbt,dum1(ib,jb,kb),8335,proc)
                if( imoist.eq.1 )  &
              call send_injsn(ni  ,jrist  ,krecy  ,recysn(1,1,1,qrecy),jrisbt,dum1(ib,jb,kb),8336,proc)
            endif
          enddo


  ! comp5b !
        ELSE

          ! receive from south-most proc (if applicable):
          proc = (myi-1)
          ! iris = width of data to send
          call mpi_send(jris,1,MPI_INTEGER,proc,8321,MPI_COMM_WORLD,ierr)
          if( jris.gt.0 )then
            ! jrisb = starting point of data in the recycle array
            call mpi_send(jrisb,1,MPI_INTEGER,proc,8322,MPI_COMM_WORLD,ierr)
            call recv_injsn(ni+1,jris  ,krecy  ,recysn(1,1,1,urecy),proc,8332,dum1(ib,jb,kb),jrisb)
            call recv_injsn(ni  ,jris+1,krecy  ,recysn(1,1,1,vrecy),proc,8331,dum1(ib,jb,kb),jrisb)
            call recv_injsn(ni  ,jris  ,krecy  ,recysn(1,1,1,wrecy),proc,8333,dum1(ib,jb,kb),jrisb)
            call recv_injsn(ni  ,jris  ,krecy  ,recysn(1,1,1,trecy),proc,8334,dum1(ib,jb,kb),jrisb)
              if( etav.ge.1 )  &
            call recv_injsn(ni  ,jris  ,krecy  ,recysn(1,1,1,erecy),proc,8335,dum1(ib,jb,kb),jrisb)
              if( imoist.eq.1 )  &
            call recv_injsn(ni  ,jris  ,krecy  ,recysn(1,1,1,qrecy),proc,8336,dum1(ib,jb,kb),jrisb)
          endif

        ENDIF

    end subroutine distribute_data_sn

!-----------------------------------------------------------------------

    ! send data from capture zone:
    subroutine   send_recysn(numi  ,numj,numk   , recysn,is,js,ks,var,timavg,dum,proc,tag,recy_cap,cm0,tjrcs1)
    use input
    use constants, only : cmemin
    use mpi
    implicit none

    integer, intent(in) :: numi,numj,numk,is,js,ks,proc,tag,tjrcs1
    real, intent(inout), dimension(irecysn,jrecysn,krecy) :: recysn
    real, intent(in), dimension(ib:ie+is,jb:je+js,kb:ke+ks) :: var
    real, intent(in), dimension(ibta:ieta,jbta:jeta,kbta:keta) :: timavg
    real, intent(inout), dimension(numi,numj,numk) :: dum
    integer, intent(inout), dimension(ib:ie,jb:je) :: recy_cap
    real, intent(in),    dimension(ib:ie,jb:je) :: cm0

    integer :: i,j,k,ierr

    do k=1,numk
    do j=1,numj
    do i=1,numi
      dum(i,j,k) = var(i,tjrcs1-1+j,k)-timavg(i,tjrcs1-1+j,k)
    enddo
    enddo
    enddo

    call mpi_send(dum,numi*numj*numk,MPI_REAL,proc,tag,MPI_COMM_WORLD,ierr)

    ! comp9 !
    if( is.eq.0 .and. js.eq.0 .and. ks.eq.1 )then
      do j=1,numj
      do i=1,numi
        if( cm0(i,tjrcs1-1+j).gt.cmemin ) recy_cap(i,tjrcs1-1+j) = 1.0
      enddo
      enddo
    endif

    end subroutine send_recysn

!-----------------------------------------------------------------------

    ! p0, recv data from capture zone:
    subroutine     recv_recysn(numi,numj,numk   , recysn,jrbt,dum           ,tag,proc)
    use input
    use mpi
    implicit none

    integer, intent(in) :: numi,numj,numk,jrbt,tag,proc
    real, intent(inout), dimension(irecysn,jrecysn,krecy) :: recysn
    real, intent(inout), dimension(numi,numj,numk) :: dum

    integer :: i,j,k,ierr
    integer, dimension(mpi_status_size) :: status

    call mpi_recv(dum,numi*numj*numk,MPI_REAL,proc,tag,MPI_COMM_WORLD,status,ierr)

    do k=1,numk
    do j=1,numj
    do i=1,numi
      recysn(i,jrbt-1+j,k) = dum(i,j,k)
    enddo
    enddo
    enddo

    end subroutine recv_recysn

!-----------------------------------------------------------------------

    ! recv data for injection zone:
    subroutine   recv_injsn(numi  ,numj,numk   , recysn,proc,tag,dum,tjrisb)
    use input
    use mpi
    implicit none

    integer, intent(in) :: numi,numj,numk,proc,tag,tjrisb
    real, intent(inout), dimension(irecysn,jrecysn,krecy) :: recysn
    real, intent(inout), dimension(numi,numj,numk) :: dum

    integer :: i,j,k,ierr
    integer, dimension(mpi_status_size) :: status

    call mpi_recv(dum,numi*numj*numk,MPI_REAL,proc,tag,MPI_COMM_WORLD,status,ierr)

    do k=1,numk
    do j=1,numj
    do i=1,numi
      recysn(i,tjrisb-1+j,k) = dum(i,j,k)
    enddo
    enddo
    enddo

    end subroutine recv_injsn

!-----------------------------------------------------------------------

    ! p0, send data to injection zone:
    subroutine     send_injsn(numi   ,numj,numk   , recysn,jrisbt,dum,tag,proc)
    use input
    use mpi
    implicit none

    integer, intent(in) :: numi,numj,numk,jrisbt,tag,proc
    real, intent(inout), dimension(irecysn,jrecysn,krecy) :: recysn
    real, intent(inout), dimension(numi,numj,numk) :: dum

    integer :: i,j,k,ierr

    do k=1,numk
    do j=1,numj
    do i=1,numi
      dum(i,j,k) = recysn(i,jrisbt-1+j,k)
    enddo
    enddo
    enddo

    call mpi_send(dum,numi*numj*numk,MPI_REAL,proc,tag,MPI_COMM_WORLD,ierr)

    end subroutine send_injsn

!-----------------------------------------------------------------------
#endif

    subroutine eddy_recycling_indices(xh,xf,yh,yf,xhref,xfref,yhref,yfref)
    use input
#ifdef MPI
    use mpi
#endif
    implicit none

    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(ib:ie+1) :: xf
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(jb:je+1) :: yf
    real, intent(in), dimension(1-ngxy:nx+ngxy+1) :: xfref,xhref
    real, intent(in), dimension(1-ngxy:ny+ngxy+1) :: yfref,yhref

    integer :: i,j,n
    real :: ds
    real, dimension(:), allocatable :: foor
    integer, dimension(:), allocatable :: fooi
#ifdef MPI
    integer :: ierr
    integer, dimension(MPI_STATUS_SIZE) :: status
#endif

      !c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c
      !c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c
      ! west&east sides of domain:


      dorecyew:  &
      IF( do_recycle_w .or. do_recycle_e )THEN

      ! ........  capture zone info  ........ !

        ! begin/end points of "capture zone" on total domain:
        wirc1 = undef
        wirc2 = undef
        eirc1 = undef
        eirc2 = undef
       ! loop through entire domain:
        do i=1,nx
          ds = 0.1*(xfref(i+1)-xfref(i))
          if( xhref(i).ge.(recy_cap_w-ds) .and. xhref(i).le.(recy_cap_w+recy_width+ds) )then
            if( wirc1.eq.undef ) wirc1 = i
            wirc2 = i
          endif
          if( xhref(i).le.(recy_cap_e+ds) .and. xhref(i).ge.(recy_cap_e-recy_width-ds) )then
            if( eirc1.eq.undef ) eirc1 = i
            eirc2 = i
          endif
        enddo

        wirc  = undef
        ! total width of capture zone
        if( wirc2.ge.0 .and. wirc1.ge.0 )then
          wirc  = wirc2-wirc1+1
        endif
        eirc  = undef
        ! total width of capture zone
        if( eirc2.ge.0 .and. eirc1.ge.0 )then
          eirc  = eirc2-eirc1+1
        endif

        ! begin/end points of "capture zone" on my subdomain (if any):
        ! irb denotes beginning i value (on total domain)
        ! note: my subdomain has no "capture" points if irb=undef
        wircs1 = undef
        wircs2 = undef
        wirb = undef
        eircs1 = undef
        eircs2 = undef
        eirb = undef
        ! loop through my subdomain:
        do i=0,ni+1
          ds = 0.1*(xf(i+1)-xf(i))
          if( xh(i).ge.(recy_cap_w-ds) .and. xh(i).le.(recy_cap_w+recy_width+ds) )then
            if( wircs1.eq.undef )then
              wircs1 = i
 !                    i for total grid    minus beginning pt    + 1
              wirb =      (myi1-1+i)       - wirc1                + 1
            endif
            wircs2 = i
          endif
          if( xh(i).le.(recy_cap_e+ds) .and. xh(i).ge.(recy_cap_e-recy_width-ds) )then
            if( eircs1.eq.undef )then
              eircs1 = i
 !                    i for total grid    minus beginning pt    + 1
              eirb =      (myi1-1+i)       - eirc1               + 1
            endif
            eircs2 = i
          endif
        enddo

        wircs  = undef
        ! total width of capture zone on my subdomain
        if( wircs2.ge.0 .and. wircs1.ge.0 )then
          wircs = wircs2-wircs1+1
        endif
        eircs  = undef
        ! total width of capture zone on my subdomain
        if( eircs2.ge.0 .and. eircs1.ge.0 )then
          eircs = eircs2-eircs1+1
        endif

      ! ........  injection zone info  ........ !

        ! begin/end points of "injection zone" on total domain:
        wiri1 = undef
        wiri2 = undef
        eiri1 = undef
        eiri2 = undef
        ! loop through entire domain:
        do i=1,nx
          ds = 0.1*(xfref(i+1)-xfref(i))
          if( xhref(i).ge.(recy_inj_w-ds) .and. xhref(i).le.(recy_inj_w+recy_width+ds) )then
            if( wiri1.eq.undef ) wiri1 = i
            wiri2 = i
          endif
          if( xhref(i).le.(recy_inj_e+ds) .and. xhref(i).ge.(recy_inj_e-recy_width-ds) )then
            if( eiri1.eq.undef ) eiri1 = i
            eiri2 = i
          endif
        enddo

        wiri  = undef
        ! total width of injection zone
        if( wiri2.ge.0 .and. wiri1.ge.0 )then
          wiri  = wiri2-wiri1+1
        endif
        eiri  = undef
        ! total width of injection zone
        if( eiri2.ge.0 .and. eiri1.ge.0 )then
          eiri  = eiri2-eiri1+1
        endif

        ! begin/end points of "injection zone" on my subdomain (if any):

        wiris1 = undef
        wiris2 = undef 
        wirisb = undef   ! (my beginning value of recycle grid)
        eiris1 = undef
        eiris2 = undef
        eirisb = undef   ! (my beginning value of recycle grid)

       ! loop through my subdomain:
        do i=0,ni+1
          ds = 0.1*(xf(i+1)-xf(i))
          if( xh(i).ge.(recy_inj_w-ds) .and. xh(i).le.(recy_inj_w+recy_width+ds) )then
            if( wiris1.eq.undef )then
              wiris1 = i
 !                    i for total grid    minus beginning pt    + 1
              wirisb =     (myi1-1+i)       - wiri1                + 1
            endif
            wiris2 = i
          endif
          if( xh(i).le.(recy_inj_e+ds) .and. xh(i).ge.(recy_inj_e-recy_width-ds) )then
            if( eiris1.eq.undef )then
              eiris1 = i
 !                    i for total grid    minus beginning pt    + 1
              eirisb =     (myi1-1+i)       - eiri1                + 1
            endif
            eiris2 = i
          endif
        enddo

        wiris  = undef
        ! total width of injection zone on my subdomain
        if( wiris2.ge.0 .and. wiris1.ge.0 )then
          wiris = wiris2-wiris1+1
        endif
        eiris  = undef
        ! total width of injection zone on my subdomain
        if( eiris2.ge.0 .and. eiris1.ge.0 )then
          eiris = eiris2-eiris1+1
        endif

      !.............

        if( wiri .ne. wirc )then
          print *,'  wiri,wirc = ',wiri,wirc
          stop 13987
        endif
        if( eiri .ne. eirc )then
          print *,'  eiri,eirc = ',eiri,eirc
          stop 13988
        endif
        if( wiri .ne. eiri )then
          print *,'  wiri,eiri = ',wiri,eiri
          stop 13989
        endif

        ! this code assumes a S-N slice; max possible length = whole (sub)domain
        ! (add 1 to account for staggered vars)
        irecywe = wiri  + 1
        jrecywe =  nj   + 1

      ENDIF  dorecyew


      !c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c
      !c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c
      ! south&north sides of domain:


      dorecysn:  &
      IF( do_recycle_s .or. do_recycle_n )THEN

      ! ........  capture zone info  ........ !

        ! begin/end points of "capture zone" on total domain:
        sjrc1 = undef
        sjrc2 = undef
        njrc1 = undef
        njrc2 = undef
       ! loop through entire domain:
        do j=1,ny
          ds = 0.1*(yfref(j+1)-yfref(j))
          if( yhref(j).ge.(recy_cap_s-ds) .and. yhref(j).le.(recy_cap_s+recy_width+ds) )then
            if( sjrc1.eq.undef ) sjrc1 = j
            sjrc2 = j
          endif
          if( yhref(j).le.(recy_cap_n+ds) .and. yhref(j).ge.(recy_cap_n-recy_width-ds) )then
            if( njrc1.eq.undef ) njrc1 = j
            njrc2 = j
          endif
        enddo

        sjrc  = undef
        ! total width of capture zone
        if( sjrc2.ge.0 .and. sjrc1.ge.0 )then
          sjrc  = sjrc2-sjrc1+1
        endif
        njrc  = undef
        ! total width of capture zone
        if( njrc2.ge.0 .and. njrc1.ge.0 )then
          njrc  = njrc2-njrc1+1
        endif

        ! begin/end points of "capture zone" on my subdomain (if any):
        ! irb denotes beginning i value
        ! note: my subdomain has no "capture" points if irb=undef
        sjrcs1 = undef
        sjrcs2 = undef
        sjrb = undef
        njrcs1 = undef
        njrcs2 = undef
        njrb = undef
        ! loop through my subdomain:
        do j=0,nj+1
          ds = 0.1*(yf(j+1)-yf(j))
          if( yh(j).ge.(recy_cap_s-ds) .and. yh(j).le.(recy_cap_s+recy_width+ds) )then
            if( sjrcs1.eq.undef )then
              sjrcs1 = j
 !                    j for total grid    minus beginning pt    + 1
              sjrb =      (myj1-1+j)       - sjrc1                + 1
            endif
            sjrcs2 = j
          endif
          if( yh(j).le.(recy_cap_n+ds) .and. yh(j).ge.(recy_cap_n-recy_width-ds) )then
            if( njrcs1.eq.undef )then
              njrcs1 = j
 !                    j for total grid    minus beginning pt    + 1
              njrb =      (myj1-1+j)       - njrc1               + 1
            endif
            njrcs2 = j
          endif
        enddo

        sjrcs  = undef
        ! total width of capture zone on my subdomain
        if( sjrcs2.ge.0 .and. sjrcs1.ge.0 )then
          sjrcs = sjrcs2-sjrcs1+1
        endif
        njrcs  = undef
        ! total width of capture zone on my subdomain
        if( njrcs2.ge.0 .and. njrcs1.ge.0 )then
          njrcs = njrcs2-njrcs1+1
        endif

      ! ........  injection zone info  ........ !

        ! begin/end points of "injection zone" on total domain:
        sjri1 = undef
        sjri2 = undef
        njri1 = undef
        njri2 = undef
        ! loop through entire domain:
        do j=1,ny
          ds = 0.1*(yfref(j+1)-yfref(j))
          if( yhref(j).ge.(recy_inj_s-ds) .and. yhref(j).le.(recy_inj_s+recy_width+ds) )then
            if( sjri1.eq.undef ) sjri1 = j
            sjri2 = j
          endif
          if( yhref(j).le.(recy_inj_n+ds) .and. yhref(j).ge.(recy_inj_n-recy_width-ds) )then
            if( njri1.eq.undef ) njri1 = j
            njri2 = j
          endif
        enddo

        sjri  = undef
        ! total width of injection zone
        if( sjri2.ge.0 .and. sjri1.ge.0 )then
          sjri  = sjri2-sjri1+1
        endif
        njri  = undef
        ! total width of injection zone
        if( njri2.ge.0 .and. njri1.ge.0 )then
          njri  = njri2-njri1+1
        endif

        ! begin/end points of "injection zone" on my subdomain (if any):

        sjris1 = undef
        sjris2 = undef
        sjrisb = undef   ! (my beginning value of recycle grid)
        njris1 = undef
        njris2 = undef
        njrisb = undef   ! (my beginning value of recycle grid)

       ! loop through my subdomain:
        do j=0,nj+1
          ds = 0.1*(yf(j+1)-yf(j))
          if( yh(j).ge.(recy_inj_s-ds) .and. yh(j).le.(recy_inj_s+recy_width+ds) )then
            if( sjris1.eq.undef )then
              sjris1 = j
 !                    j for total grid    minus beginning pt    + 1
              sjrisb =     (myj1-1+j)       - sjri1                + 1
            endif
            sjris2 = j
          endif
          if( yh(j).le.(recy_inj_n+ds) .and. yh(j).ge.(recy_inj_n-recy_width-ds) )then
            if( njris1.eq.undef )then
              njris1 = j
 !                    j for total grid    minus beginning pt    + 1
              njrisb =     (myj1-1+j)       - njri1                + 1
            endif
            njris2 = j
          endif
        enddo

        sjris  = undef
        ! total width of injection zone on my subdomain
        if( sjris2.ge.0 .and. sjris1.ge.0 )then
          sjris = sjris2-sjris1+1
        endif
        njris  = undef
        ! total width of injection zone on my subdomain
        if( njris2.ge.0 .and. njris1.ge.0 )then
          njris = njris2-njris1+1
        endif

      !.............

        if( sjri .ne. sjrc )then
          print *,'  sjri,sjrc = ',sjri,sjrc
          stop 13987
        endif
        if( njri .ne. njrc )then
          print *,'  njri,njrc = ',njri,njrc
          stop 13988
        endif
        if( sjri .ne. njri )then
          print *,'  sjri,njri = ',sjri,njri
          stop 13989
        endif

        ! this code assumes a S-N slice over whole domain:
        ! add 1 to account for staggered vars
        irecysn =  ni   + 1
        jrecysn = sjri  + 1

      ENDIF  dorecysn


      !c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c
      !c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c


          ! print info to file:

            allocate( foor(6) )
            foor = 0.0
            allocate( fooi(125) )
            fooi = 0

            foor(1)  = recy_width
            foor(2)  = recy_depth
            foor(3)  = recy_cap_w
            foor(4)  = recy_cap_e
            foor(5)  = recy_cap_s
            foor(6)  = recy_cap_n

            fooi(  1) = wirc1
            fooi(  2) = wirc2
            fooi(  3) = wirc
            fooi(  4) = wircs1
            fooi(  5) = wircs2
            fooi(  6) = wircs
            fooi(  7) = wirb
            fooi(  8) = wiri1
            fooi(  9) = wiri2
            fooi( 10) = wiri
            fooi( 11) = wiris1
            fooi( 12) = wiris2
            fooi( 13) = wiris
            fooi( 14) = wirisb

            fooi( 15) = eirc1
            fooi( 16) = eirc2
            fooi( 17) = eirc
            fooi( 18) = eircs1
            fooi( 19) = eircs2
            fooi( 20) = eircs
            fooi( 21) = eirb
            fooi( 22) = eiri1
            fooi( 23) = eiri2
            fooi( 24) = eiri
            fooi( 25) = eiris1
            fooi( 26) = eiris2
            fooi( 27) = eiris
            fooi( 28) = eirisb

            fooi( 29) = sjrc1
            fooi( 30) = sjrc2
            fooi( 31) = sjrc
            fooi( 32) = sjrcs1
            fooi( 33) = sjrcs2
            fooi( 34) = sjrcs
            fooi( 35) = sjrb
            fooi( 36) = sjri1
            fooi( 37) = sjri2
            fooi( 38) = sjri
            fooi( 39) = sjris1
            fooi( 40) = sjris2
            fooi( 41) = sjris
            fooi( 42) = sjrisb

            fooi( 43) = njrc1
            fooi( 44) = njrc2
            fooi( 45) = njrc
            fooi( 46) = njrcs1
            fooi( 47) = njrcs2
            fooi( 48) = njrcs
            fooi( 49) = njrb
            fooi( 50) = njri1
            fooi( 51) = njri2
            fooi( 52) = njri
            fooi( 53) = njris1
            fooi( 54) = njris2
            fooi( 55) = njris
            fooi( 56) = njrisb

            fooi( 57) = ni
            fooi( 58) = nj
            fooi( 59) = myi
            fooi( 60) = myj

        IF( myid.eq.0 )THEN

          open(unit=10,file='recycle.info',status='unknown')

        do n = 0 , (numprocs-1)

#ifdef MPI
          if( n.ne.0 )then
            call mpi_recv(foor  ,6 ,MPI_REAL   ,n,8001,MPI_COMM_WORLD,status,ierr)
            call mpi_recv(fooi  ,60,MPI_INTEGER,n,8003,MPI_COMM_WORLD,status,ierr)
          endif
#endif

          write(10,*) ' --------------------------- '
          write(10,*) '  proc,ni,nj = ',n,fooi(57),fooi(58)
          write(10,*) '  myi,myj    = ',fooi(59),fooi(60)
          write(10,*) 
          write(10,*) '  recy_width,recy_depth = ',foor(1),foor(2)
          write(10,*) 
          write(10,*) '  recy_cap_w         = ',foor(3)
          write(10,*) '  wirc1,wirc2,wirc       = ',fooi( 1),fooi( 2),fooi( 3)
          write(10,*) '  wircs1,wircs2,wircs    = ',fooi( 4),fooi( 5),fooi( 6)
          write(10,*) '  wirb                   = ',fooi( 7)
          write(10,*) '  wiri1,wiri2,wiri       = ',fooi( 8),fooi( 9),fooi(10)
          write(10,*) '  wiris1,wiris2,wiris    = ',fooi(11),fooi(12),fooi(13)
          write(10,*) '  wirisb                 = ',fooi(14)
          write(10,*) 
          write(10,*) '  recy_cap_e          = ',foor(4)
          write(10,*) '  eirc1,eirc2,eirc       = ',fooi(15),fooi(16),fooi(17)
          write(10,*) '  eircs1,eircs2,eircs    = ',fooi(18),fooi(19),fooi(20)
          write(10,*) '  eirb                   = ',fooi(21)
          write(10,*) '  eiri1,eiri2,eiri       = ',fooi(22),fooi(23),fooi(24)
          write(10,*) '  eiris1,eiris2,eiris    = ',fooi(25),fooi(26),fooi(27)
          write(10,*) '  eirisb                 = ',fooi(28)
          write(10,*) 
          write(10,*) '  recy_cap_s          = ',foor(5)
          write(10,*) '  sjrc1,sjrc2,sjrc       = ',fooi(29),fooi(30),fooi(31)
          write(10,*) '  sjrcs1,sjrcs2,sjrcs    = ',fooi(32),fooi(33),fooi(34)
          write(10,*) '  sjrb                   = ',fooi(35)
          write(10,*) '  sjri1,sjri2,sjri       = ',fooi(36),fooi(37),fooi(38)
          write(10,*) '  sjris1,sjris2,sjris    = ',fooi(39),fooi(40),fooi(41)
          write(10,*) '  sjrisb                 = ',fooi(42)
          write(10,*) 
          write(10,*) '  recy_cap_n          = ',foor(6)
          write(10,*) '  njrc1,njrc2,njrc       = ',fooi(43),fooi(44),fooi(45)
          write(10,*) '  njrcs1,njrcs2,njrcs    = ',fooi(46),fooi(47),fooi(48)
          write(10,*) '  njrb                   = ',fooi(49)
          write(10,*) '  njri1,njri2,njri       = ',fooi(50),fooi(51),fooi(52)
          write(10,*) '  njris1,njris2,njris    = ',fooi(53),fooi(54),fooi(55)
          write(10,*) '  njrisb                 = ',fooi(56)
          write(10,*) 
        enddo

          write(10,*) ' --------------------------- '

          close(unit=10)

#ifdef MPI
        ELSE
            call mpi_send(foor  ,6 ,MPI_REAL   ,0,8001,MPI_COMM_WORLD,ierr)
            call mpi_send(fooi  ,60,MPI_INTEGER,0,8003,MPI_COMM_WORLD,ierr)
#endif
        ENDIF

        deallocate( foor )
        deallocate( fooi )


      !c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c
      !c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c-c

    end subroutine eddy_recycling_indices

!-----------------------------------------------------------------------

  end module eddy_recycle
