  MODULE pdcomp_module

  implicit none

  private
  public :: pidcomp

  CONTAINS

      subroutine pidcomp(dt,xh,rxh,arh1,arh2,uh,xf,rxf,arf1,arf2,uf,vh,vf,          &
                         gz,rgz,gzu,gzv,mh,rmh,mf,rmf,rds,rdsf,c1,c2,f2d,wprof,     &
                         pi0,th0,rth0,thv0,qv0,qc0,qi0,rho0,rr0,rf0,rrf0,u0,v0,     &
                         dum1,dum2,dum3,dum4,dum5,dum6,dum7,dum8,divx,              &
                         u3d,rru,uten,uten1,v3d,rrv,vten,vten1,w3d,rrw,wten,wten1,  &
                         rho,pp3d,th3d,q3d,udiag,vdiag,wdiag,pdiag,                 &
                         cfb,cfa,cfc,ad1,ad2,pdt,lgbth,lgbph,                       &
                         bndy,kbdy,hflxw,hflxe,hflxs,hflxn,                         &
                         myi1p,myi2p,myj1p,myj2p,                                   &
                         myi1pp,myi2pp,myj1pp,myj2pp,                               &
                         pgrid1,cgrid1,cgrid2,psenda,precva,psendb,precvb,psendc,precvc,psendd,precvd, &
                         rhsx,transx,rhsy,transy,npcomm,nplist,npi1,npi2,npj1,npj2,npk1,npk2)

      use input
      use constants
      use poiss_module
      use ib_module
#ifdef MPI
      use mpi
#endif

      implicit none

      real, intent(in) :: dt
      real, intent(in), dimension(ib:ie) :: xh,rxh,arh1,arh2,uh
      real, intent(in), dimension(ib:ie+1) :: xf,rxf,arf1,arf2,uf
      real, intent(in), dimension(jb:je) :: vh
      real, intent(in), dimension(jb:je+1) :: vf
      real, intent(in), dimension(itb:ite,jtb:jte) :: gz,rgz,gzu,gzv
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: mh,rmh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: mf,rmf
      real, intent(in), dimension(kb:ke) :: rds
      real, intent(in), dimension(kb:ke+1) :: rdsf
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: c1,c2
      real, intent(in), dimension(ib:ie,jb:je) :: f2d
      real, intent(in), dimension(kb:ke) :: wprof
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: pi0,th0,rth0,thv0,qv0,qc0,qi0,rho0,rr0,rf0,rrf0
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u0
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v0
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1,dum2,dum3,dum4,dum5,dum6,dum7,dum8,divx
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: rru,uten,uten1
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: rrv,vten,vten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: rrw,wten,wten1
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: rho,pp3d,th3d
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: q3d
      real, intent(inout) , dimension(ibdv:iedv,jbdv:jedv,kbdv:kedv,nudiag) :: udiag
      real, intent(inout) , dimension(ibdv:iedv,jbdv:jedv,kbdv:kedv,nvdiag) :: vdiag
      real, intent(inout) , dimension(ibdv:iedv,jbdv:jedv,kbdv:kedv,nwdiag) :: wdiag
      real, intent(inout) , dimension(ibdp:iedp,jbdp:jedp,kbdp:kedp,npdiag) :: pdiag
      real, intent(in), dimension(ipb:ipe,jpb:jpe,kpb:kpe) :: cfb
      real, intent(in), dimension(kpb:kpe) :: cfa,cfc,ad1,ad2
      complex, intent(inout), dimension(ipb:ipe,jpb:jpe,kpb:kpe) :: pdt,lgbth,lgbph
      logical, intent(in), dimension(ibib:ieib,jbib:jeib,kbib:keib) :: bndy
      integer, intent(in), dimension(ibib:ieib,jbib:jeib) :: kbdy
      integer, intent(in), dimension(ibib:ieib,jbib:jeib,kmaxib) :: hflxw,hflxe,hflxs,hflxn

      integer, intent(in), dimension(0:numprocs-1) :: myi1p,myi2p,myj1p,myj2p
      integer, intent(in), dimension(0:numprocs-1) :: myi1pp,myi2pp,myj1pp,myj2pp
      real, intent(inout), dimension(pi1a:pi2a,pj1a:pj2a,pk1a:pk2a) :: pgrid1
      complex, intent(inout), dimension(pi1a:pi2a,pj1a:pj2a,pk1a:pk2a) :: cgrid1
      complex, intent(inout), dimension(pi1b:pi2b,pj1b:pj2b,pk1b:pk2b) :: cgrid2
      real, intent(inout), dimension(pimaxa,pjmaxa,pkmaxa,pnmaxa) :: psenda,precva
      complex, intent(inout), dimension(pimaxb,pjmaxb,pkmaxb,pnmaxb) :: psendb,precvb
      complex, intent(inout), dimension(pimaxc,pjmaxc,pkmaxc,pnmaxc) :: psendc,precvc
      real, intent(inout), dimension(pimaxd,pjmaxd,pkmaxd,pnmaxd) :: psendd,precvd
      double complex, intent(inout), dimension(pi1b:pi2b) :: rhsx,transx
      double complex, intent(inout), dimension(pj1a:pj2a) :: rhsy,transy
      integer, intent(in), dimension(8) :: npcomm
      integer, intent(in), dimension(8,numprocs) :: nplist,npi1,npi2,npj1,npj2,npk1,npk2

      integer :: i,j,k,n
      real :: tem,dudz,dvdz
      double precision :: pavg1,pavg2
      logical :: doit
#ifdef MPI
      integer :: ierr
#endif

      !--------------------------------------------------------------!

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=1,nk+1
        do j=1,nj+1
        do i=1,ni+1
          uten(i,j,k) = 0.0
          vten(i,j,k) = 0.0
          wten(i,j,k) = 0.0
          divx(i,j,k) = 0.0
        enddo
        enddo
        enddo

      !--------------------------------------------------------------!
      ! buoyancy pressure:

        if( wd_buoy.lt.1 )then
#ifdef MPI
          call MPI_BARRIER (MPI_COMM_WORLD,ierr)
#endif
          if(myid.eq.0) print *
          if(myid.eq.0) print *,'  pidcomp: wd_buoy = ',wd_buoy
          if(myid.eq.0) print *
#ifdef MPI
          call MPI_BARRIER (MPI_COMM_WORLD,ierr)
#endif
          call stopcm1
        endif

        if(myid.eq.0) print *,'  npbuoy '

        call     poiss(uh,vh,mh,rmh,mf,rmf,pi0,thv0,rho0,rf0,                            &
                       dum2,dum3,dum4,dum5,divx,pdiag(ibdp,jbdp,kbdp,npbuoy),uten,vten,wdiag(ibdv,jbdv,kbdv,wd_buoy),  &
                       cfb,cfa,cfc,ad1,ad2,pdt,lgbth,lgbph,dt,                           &
                       myi1p,myi2p,myj1p,myj2p,                                          &
                       myi1pp,myi2pp,myj1pp,myj2pp,                                      &
                       pgrid1,cgrid1,cgrid2,psenda,precva,psendb,precvb,psendc,precvc,psendd,precvd,   &
                       rhsx,transx,rhsy,transy,npcomm,nplist,npi1,npi2,npj1,npj2,npk1,npk2)

        ! Adjust mean pressure ... set average value at upper-most level to 
        ! mean of actual pp3d field:

        pavg1 = 0.0
        pavg2 = 0.0

        do j=1,nj
        do i=1,ni
          pavg1 = pavg1+pp3d(i,j,nk)
          pavg2 = pavg2+pdiag(i,j,nk,npbuoy)
        enddo
        enddo

#ifdef MPI
        call MPI_ALLREDUCE(MPI_IN_PLACE,pavg1,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
        call MPI_ALLREDUCE(MPI_IN_PLACE,pavg2,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
#endif

        pavg1 = pavg1/dble(nx*ny)
        pavg2 = pavg2/dble(nx*ny)

        tem = sngl(pavg1-pavg2)

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          pdiag(i,j,k,npbuoy) = pdiag(i,j,k,npbuoy)+tem
        enddo
        enddo
        enddo

      !--------------------------------------------------------------!
      ! linear dynamic pressure:

        if(myid.eq.0) print *,'  npdl '

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k,dudz,dvdz)
        do k=2,nk
          dudz = -0.5*rf0(1,1,k)*(u0(1,1,k)-u0(1,1,k-1))*rdz*mf(1,1,k)
          dvdz = -0.5*rf0(1,1,k)*(v0(1,1,k)-v0(1,1,k-1))*rdz*mf(1,1,k)
          do j=1,nj+1
          do i=1,ni+1
            dum1(i,j,k) = dudz*(w3d(i-1,j,k)+w3d(i,j,k))
            dum2(i,j,k) = dvdz*(w3d(i,j-1,k)+w3d(i,j,k))
          enddo
          enddo
        enddo

        !$omp parallel do default(shared)  &
        !$omp private(i,j)
        do j=1,nj+1
        do i=1,ni+1
          dum1(i,j,1) = 0.0
          dum1(i,j,nk+1) = 0.0
          dum2(i,j,1) = 0.0
          dum2(i,j,nk+1) = 0.0
        enddo
        enddo

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k,tem)
        do k=1,nk
          tem = 0.5*rr0(1,1,k)
          do j=1,nj+1
          do i=1,ni+1
            uten(i,j,k) = tem*(dum1(i,j,k)+dum1(i,j,k+1))
            vten(i,j,k) = tem*(dum2(i,j,k)+dum2(i,j,k+1))
            wten(i,j,k) = 0.0
          enddo
          enddo
        enddo

        call     poiss(uh,vh,mh,rmh,mf,rmf,pi0,thv0,rho0,rf0,                            &
                       dum2,dum3,dum4,dum5,divx,pdiag(ibdp,jbdp,kbdp,npdl),uten,vten,wten,  &
                       cfb,cfa,cfc,ad1,ad2,pdt,lgbth,lgbph,dt,                           &
                       myi1p,myi2p,myj1p,myj2p,                                          &
                       myi1pp,myi2pp,myj1pp,myj2pp,                                      &
                       pgrid1,cgrid1,cgrid2,psenda,precva,psendb,precvb,psendc,precvc,psendd,precvd,   &
                       rhsx,transx,rhsy,transy,npcomm,nplist,npi1,npi2,npj1,npj2,npk1,npk2)

        ! Adjust mean pressure ... set average value at upper-most level to zero:

        pavg2 = 0.0

        do j=1,nj
        do i=1,ni
          pavg2 = pavg2+pdiag(i,j,nk,npdl)
        enddo
        enddo

#ifdef MPI
        call MPI_ALLREDUCE(MPI_IN_PLACE,pavg2,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
#endif

        pavg2 = pavg2/dble(nx*ny)

        tem = sngl(0.0d0-pavg2)

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          pdiag(i,j,k,npdl) = pdiag(i,j,k,npdl)+tem
        enddo
        enddo
        enddo

      !--------------------------------------------------------------!
      ! nonlinear dynamic pressure:

        if(myid.eq.0) print *,'  npdn '

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=1,nk
        do j=1,nj+1
        do i=1,ni+1
          ! subtract tendency from linear component from actual tendency:
          uten(i,j,k) = udiag(i,j,k,ud_adv)-uten(i,j,k)
          vten(i,j,k) = vdiag(i,j,k,vd_adv)-vten(i,j,k)
          wten(i,j,k) = wdiag(i,j,k,wd_adv)
        enddo
        enddo
        enddo

        call     poiss(uh,vh,mh,rmh,mf,rmf,pi0,thv0,rho0,rf0,                            &
                       dum2,dum3,dum4,dum5,divx,pdiag(ibdp,jbdp,kbdp,npdnl),uten,vten,wten,  &
                       cfb,cfa,cfc,ad1,ad2,pdt,lgbth,lgbph,dt,                           &
                       myi1p,myi2p,myj1p,myj2p,                                          &
                       myi1pp,myi2pp,myj1pp,myj2pp,                                      &
                       pgrid1,cgrid1,cgrid2,psenda,precva,psendb,precvb,psendc,precvc,psendd,precvd,   &
                       rhsx,transx,rhsy,transy,npcomm,nplist,npi1,npi2,npj1,npj2,npk1,npk2)

        ! Adjust mean pressure ... set average value at upper-most level to zero:

        pavg2 = 0.0

        do j=1,nj
        do i=1,ni
          pavg2 = pavg2+pdiag(i,j,nk,npdnl)
        enddo
        enddo

#ifdef MPI
        call MPI_ALLREDUCE(MPI_IN_PLACE,pavg2,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
#endif

        pavg2 = pavg2/dble(nx*ny)

        tem = sngl(0.0d0-pavg2)

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          pdiag(i,j,k,npdnl) = pdiag(i,j,k,npdnl)+tem
        enddo
        enddo
        enddo

      !--------------------------------------------------------------!
      !  Coriolis:

      IF( icor.eq.1 )THEN

        if(myid.eq.0) print *,'  npcor '

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=1,nk
        do j=1,nj+1
        do i=1,ni+1
          uten(i,j,k) = udiag(i,j,k,ud_cor)
          vten(i,j,k) = vdiag(i,j,k,vd_cor)
          wten(i,j,k) = 0.0
        enddo
        enddo
        enddo

        call     poiss(uh,vh,mh,rmh,mf,rmf,pi0,thv0,rho0,rf0,                            &
                       dum2,dum3,dum4,dum5,divx,pdiag(ibdp,jbdp,kbdp,npcor),uten,vten,wten,  &
                       cfb,cfa,cfc,ad1,ad2,pdt,lgbth,lgbph,dt,                           &
                       myi1p,myi2p,myj1p,myj2p,                                          &
                       myi1pp,myi2pp,myj1pp,myj2pp,                                      &
                       pgrid1,cgrid1,cgrid2,psenda,precva,psendb,precvb,psendc,precvc,psendd,precvd,   &
                       rhsx,transx,rhsy,transy,npcomm,nplist,npi1,npi2,npj1,npj2,npk1,npk2)

        ! Adjust mean pressure ... set average value at upper-most level to zero:

        pavg2 = 0.0

        do j=1,nj
        do i=1,ni
          pavg2 = pavg2+pdiag(i,j,nk,npcor)
        enddo
        enddo

#ifdef MPI
        call MPI_ALLREDUCE(MPI_IN_PLACE,pavg2,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
#endif

        pavg2 = pavg2/dble(nx*ny)

        tem = sngl(0.0d0-pavg2)

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          pdiag(i,j,k,npcor) = pdiag(i,j,k,npcor)+tem
        enddo
        enddo
        enddo

      ENDIF

      !--------------------------------------------------------------!
      !  turbulence:

      IF( npturb.ge.1 )THEN

        if(myid.eq.0) print *,'  npturb '

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=1,nk
        do j=1,nj+1
        do i=1,ni+1
          uten(i,j,k) = udiag(i,j,k,ud_turb)
          vten(i,j,k) = vdiag(i,j,k,vd_turb)
          wten(i,j,k) = wdiag(i,j,k,wd_turb)
          divx(i,j,k) = 0.0
        enddo
        enddo
        enddo

        call     poiss(uh,vh,mh,rmh,mf,rmf,pi0,thv0,rho0,rf0,                            &
                       dum2,dum3,dum4,dum5,divx,pdiag(ibdp,jbdp,kbdp,npturb),uten,vten,wten,  &
                       cfb,cfa,cfc,ad1,ad2,pdt,lgbth,lgbph,dt,                           &
                       myi1p,myi2p,myj1p,myj2p,                                          &
                       myi1pp,myi2pp,myj1pp,myj2pp,                                      &
                       pgrid1,cgrid1,cgrid2,psenda,precva,psendb,precvb,psendc,precvc,psendd,precvd,   &
                       rhsx,transx,rhsy,transy,npcomm,nplist,npi1,npi2,npj1,npj2,npk1,npk2)

        ! Adjust mean pressure ... set average value at upper-most level to zero:

        pavg2 = 0.0

        do j=1,nj
        do i=1,ni
          pavg2 = pavg2+pdiag(i,j,nk,npturb)
        enddo
        enddo

#ifdef MPI
        call MPI_ALLREDUCE(MPI_IN_PLACE,pavg2,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
#endif

        pavg2 = pavg2/dble(nx*ny)

        tem = sngl(0.0d0-pavg2)

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          pdiag(i,j,k,npturb) = pdiag(i,j,k,npturb)+tem
        enddo
        enddo
        enddo

      ENDIF

      !--------------------------------------------------------------!
      ! other terms ...?

      !--------------------------------------------------------------!

      end subroutine pidcomp

  END MODULE pdcomp_module
