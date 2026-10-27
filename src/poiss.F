  MODULE poiss_module

  implicit none

  private
  public :: poiss

  CONTAINS

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine poiss(uh,vh,mh,rmh,mf,rmf,pi0,thv0,rho0,rf0,                            &
                       dum1,dum2,dum3,def ,divx,ppi,uten,vten,wten,                      &
                       cfb,cfa,cfc, d1, d2,pdt,lgbth,lgbph,dttmp,                        &
                       myi1p,myi2p,myj1p,myj2p,                                          &
                       myi1pp,myi2pp,myj1pp,myj2pp,                                      &
                       pgrid1,cgrid1,cgrid2,psenda,precva,psendb,precvb,psendc,precvc,psendd,precvd,   &
                       rhsx,transx,rhsy,transy,npcomm,nplist,npi1,npi2,npj1,npj2,npk1,npk2)


      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,nx,ny,rmp,numprocs,                  &
                        ipb,ipe,jpb,jpe,kpb,kpe,                                        &
                        pi1a,pi2a,pj1a,pj2a,pk1a,pk2a,                                  &
                        pi1b,pi2b,pj1b,pj2b,pk1b,pk2b,                                  &
                        pimaxa,pjmaxa,pkmaxa,pnmaxa,                                    &
                        pimaxb,pjmaxb,pkmaxb,pnmaxb,                                    &
                        pimaxc,pjmaxc,pkmaxc,pnmaxc,                                    &
                        pimaxd,pjmaxd,pkmaxd,pnmaxd,                                    &
                        axisymm,imirror,jmirror,                                        &
                        si1,si2,sj1,sj2,ssk1,ssk2,nxp,nyp,vi1,vi2,vj1,vj2,vk1,vk2,      &
                        ui1,ui2,uj1,uj2,uk1,uk2,vi1,vi2,vj1,vj2,vk1,vk2,                &
                        ti1,ti2,tj1,tj2,ttk1,ttk2,                                      &
                        rdx,rdy,rdz,                                                    &
                        myid,timestats,time_poiss,mytime
      use singleton , only : fft
#ifdef MPI
      use mpi
#endif
      implicit none

      real, intent(in), dimension(ib:ie) :: uh
      real, intent(in), dimension(jb:je) :: vh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: mh,rmh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: mf,rmf
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: pi0,thv0,rho0,rf0
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum1,dum2,dum3,def,ppi
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: divx
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: uten
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: vten
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: wten
      real, intent(in), dimension(ipb:ipe,jpb:jpe,kpb:kpe) :: cfb
      real, intent(in), dimension(kpb:kpe) :: cfa,cfc,d1,d2
      complex, intent(inout), dimension(ipb:ipe,jpb:jpe,kpb:kpe) :: pdt,lgbth,lgbph
      real, intent(in) :: dttmp
      integer, intent(in), dimension(8) :: npcomm
      integer, intent(in), dimension(8,numprocs) :: nplist,npi1,npi2,npj1,npj2,npk1,npk2

      integer :: i,j,k,n,nn,nsize,index,i1,j1,k1,ierr
      integer :: nitmp,njtmp,nktmp
      real :: rdt,tem,tem2
      real, dimension(nk) :: r1,deft2
      complex :: temc

      real, intent(inout), dimension(pi1a:pi2a,pj1a:pj2a,pk1a:pk2a) :: pgrid1
      complex, intent(inout), dimension(pi1a:pi2a,pj1a:pj2a,pk1a:pk2a) :: cgrid1
      complex, intent(inout), dimension(pi1b:pi2b,pj1b:pj2b,pk1b:pk2b) :: cgrid2
      real, intent(inout), dimension(pimaxa,pjmaxa,pkmaxa,pnmaxa) :: psenda,precva
      complex, intent(inout), dimension(pimaxb,pjmaxb,pkmaxb,pnmaxb) :: psendb,precvb
      complex, intent(inout), dimension(pimaxc,pjmaxc,pkmaxc,pnmaxc) :: psendc,precvc
      real, intent(inout), dimension(pimaxd,pjmaxd,pkmaxd,pnmaxd) :: psendd,precvd
      double complex, intent(inout), dimension(pi1b:pi2b) :: rhsx,transx
      double complex, intent(inout), dimension(pj1a:pj2a) :: rhsy,transy
      integer, intent(in), dimension(0:numprocs-1) :: myi1p,myi2p,myj1p,myj2p
      integer, intent(in), dimension(0:numprocs-1) :: myi1pp,myi2pp,myj1pp,myj2pp

#ifdef MPI
      integer, dimension(numprocs) :: req1,req2
      integer, dimension(mpi_status_size,numprocs) :: status1,status2
      integer, dimension(numprocs) :: req3,req4
      integer, dimension(mpi_status_size,numprocs) :: status3,status4
      integer, dimension(numprocs) :: req5,req6
      integer, dimension(mpi_status_size,numprocs) :: status5,status6
      integer, dimension(numprocs) :: req7,req8
      integer, dimension(mpi_status_size,numprocs) :: status8
#endif

      IF(axisymm.eq.1)THEN
        if(myid.eq.0)then
          print *
          print *,'  The anelastic/incompressible solver cannot be '
          print *,'  used with the axisymmetric model(yet)'
          print *
          print *,'  Stopping model ...'
          print *
        endif
        call stopcm1
      ENDIF

!-----------------------------------------------------------------------
!!!
!!!  Get the forcing from the exact numerical representation
!!!  of the right-hand side of the momentum equation
!!!
!!!  The divx term reduces accumulation of numerical errors over time
!!!
!!!
!!! fourier transform the total forcing, then forward part of tridiagonal solver:
!!!

      rdt = 1.0/dttmp

      !$omp parallel do default(shared)  &
      !$omp private(i,j,k,tem2)
      do k=1,nk
      do j=1,nj
      do i=1,ni
        tem2=rho0(1,1,k)*( (uten(i+1,j,k)-uten(i,j,k))*rdx*uh(i)          &
                          +(vten(i,j+1,k)-vten(i,j,k))*rdy*vh(j) )        &
                          +( rf0(i,j,k+1)*wten(i,j,k+1)                   &
                            -rf0(i,j,k  )*wten(i,j,k  ) )*rdz*mh(i,j,k)   &
                        +divx(i,j,k)*rdt
#ifdef MPI
    ! MPI: use def array:
        def(i,j,k)=tem2
#else
    ! not MPI: use pgrid1 array:
        pgrid1(i,j,k)=tem2
#endif
      enddo
      enddo
      enddo


#ifdef MPI
      !-----------------------------------------------------------------------
      !  COMM, Part 1:  grid0 (def) to gridA (pgrid1)

      ! start recvs
      do n=1,npcomm(1)
        nitmp = (npi2(1,n)-npi1(1,n))+1
        njtmp = (npj2(1,n)-npj1(1,n))+1
        nktmp = (npk2(1,n)-npk1(1,n))+1
        nsize = (npi2(1,n)-npi1(1,n)+1)*(npj2(1,n)-npj1(1,n)+1)*(npk2(1,n)-npk1(1,n)+1)
        nn = nplist(1,n)
        call mpi_irecv(precva(1,1,1,n),nsize,MPI_REAL,nn,nn,MPI_COMM_WORLD,req1(n),ierr)
      enddo

      ! start sends
      do n=1,npcomm(2)
        nitmp = (npi2(2,n)-npi1(2,n))+1
        njtmp = (npj2(2,n)-npj1(2,n))+1
        nktmp = (npk2(2,n)-npk1(2,n))+1
        nsize = nitmp*njtmp*nktmp
        nn = nplist(2,n)
        i1 = npi1(2,n) - myi1p(myid)
        j1 = npj1(2,n) - myj1p(myid)
        k1 = npk1(2,n) - 1
        call prep_real(def,psenda(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,ib,ie,jb,je,kb,ke)
        call mpi_isend(psenda(1,1,1,n),nsize,MPI_REAL,nn,myid,MPI_COMM_WORLD,req2(n),ierr)
      enddo


      ! data I already have:
      if( abs(si1).lt.1e8 .and. abs(sj1).lt.1e8 .and. abs(ssk1).lt.1e8 .and.  &
          abs(si2).lt.1e8 .and. abs(sj2).lt.1e8 .and. abs(ssk2).lt.1e8 )then

        i1 = -myi1p(myid) + 1
        j1 = -myj1p(myid) + 1

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=ssk1,ssk2
        do j=sj1,sj2
        do i=si1,si2
          pgrid1(i,j,k) = def(i1+i,j1+j,k)
        enddo
        enddo
        enddo

      endif

      do nn=1,npcomm(1)
        call MPI_WAITANY(npcomm(1),req1(1:npcomm(1)),index,MPI_STATUS_IGNORE,ierr)
        n = index
        nitmp = (npi2(1,n)-npi1(1,n))+1
        njtmp = (npj2(1,n)-npj1(1,n))+1
        nktmp = (npk2(1,n)-npk1(1,n))+1
        nsize = nitmp*njtmp*nktmp
        i1 = npi1(1,n)-1
        j1 = npj1(1,n)-1
        k1 = npk1(1,n)-1
        call get_real(pgrid1,precva(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,pi1a,pi2a,pj1a,pj2a,pk1a,pk2a)
      enddo

    !-----------------------------------------------------------------------
    !  For mirror boundary conditions (eg, open lateral boundaries)

    ifimirror1:  &
    IF( imirror.eq.1 )THEN

      ! start recvs
      do n=1,npcomm(7)
        nitmp = (npi2(7,n)-npi1(7,n))+1
        njtmp = (npj2(7,n)-npj1(7,n))+1
        nktmp = (npk2(7,n)-npk1(7,n))+1
        nsize = (npi2(7,n)-npi1(7,n)+1)*(npj2(7,n)-npj1(7,n)+1)*(npk2(7,n)-npk1(7,n)+1)
        nn = nplist(7,n)
        call mpi_irecv(precvd(1,1,1,n),nsize,MPI_REAL,nn,nn,MPI_COMM_WORLD,req7(n),ierr)
      enddo

      ! start sends
      if( npcomm(8).ge.1 )then
      do n=1,npcomm(8)
        nitmp = (npi2(8,n)-npi1(8,n))+1
        njtmp = (npj2(8,n)-npj1(8,n))+1
        nktmp = (npk2(8,n)-npk1(8,n))+1
        nsize = nitmp*njtmp*nktmp
        nn = nplist(8,n)
        i1 = ( nxp+1 - npi1(8,n) ) + 1 - myi1p(myid) + 1
        j1 = npj1(8,n) - myj1p(myid)
        k1 = npk1(8,n) - 1
        call prep_real_mirror(def,psendd(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,ib,ie,jb,je,kb,ke)
        call mpi_isend(psendd(1,1,1,n),nsize,MPI_REAL,nn,myid,MPI_COMM_WORLD,req8(n),ierr)
      enddo
      endif

      ! data I already have:
      if( abs(vi1).lt.1e8 .and. abs(vj1).lt.1e8 .and. abs(vk1).lt.1e8 .and.  &
          abs(vi2).lt.1e8 .and. abs(vj2).lt.1e8 .and. abs(vk2).lt.1e8 )then

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=vk1,vk2
        do j=vj1,vj2
        do i=vi1,vi2
          pgrid1(i,j,k) = def( (nxp+1-i)-myi1p(myid)+1 , j-myj1p(myid)+1 , k )
        enddo
        enddo
        enddo

      endif

      do nn=1,npcomm(7)
        call MPI_WAITANY(npcomm(7),req7(1:npcomm(7)),index,MPI_STATUS_IGNORE,ierr)
        n = index
        nitmp = (npi2(7,n)-npi1(7,n))+1
        njtmp = (npj2(7,n)-npj1(7,n))+1
        nktmp = (npk2(7,n)-npk1(7,n))+1
        nsize = nitmp*njtmp*nktmp
        i1 = npi1(7,n)-1
        j1 = npj1(7,n)-1
        k1 = npk1(7,n)-1
        call get_real(pgrid1,precvd(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,pi1a,pi2a,pj1a,pj2a,pk1a,pk2a)
      enddo

    ENDIF  ifimirror1

#endif
    !-----------------------------------------------------------------------
    !  mirror boundary conditions (eg, for open lateral boundaries)

#ifndef MPI
    ! not MPI:
      IF( imirror.eq.1 .or. jmirror.eq.1 )THEN
        ! prep mirrored array:
        if(imirror.eq.1)then
          !$omp parallel do default(shared)  &
          !$omp private(i,j,k)
          do k=pk1a,pk2a
          do j=1,nj
          do i=1,ni
            pgrid1(ipe+1-i,j,k)=pgrid1(i,j,k)
          enddo
          enddo
          enddo
        endif
        if(jmirror.eq.1)then
          !$omp parallel do default(shared)  &
          !$omp private(i,j,k)
          do k=pk1a,pk2a
          do j=1,nj
          do i=1,ni
            pgrid1(i,jpe+1-j,k)=pgrid1(i,j,k)
          enddo
          enddo
          enddo
        endif
        if(imirror.eq.1.and.jmirror.eq.1)then
          !$omp parallel do default(shared)  &
          !$omp private(i,j,k)
          do k=pk1a,pk2a
          do j=1,nj
          do i=1,ni
            pgrid1(ipe+1-i,jpe+1-j,k)=pgrid1(i,j,k)
          enddo
          enddo
          enddo
        endif
      ENDIF
#else
      if( jmirror.eq.1 )then
        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=pk1a,pk2a
        do j=1,ny
        do i=pi1a,pi2a
          pgrid1(i,nyp+1-j,k)=pgrid1(i,j,k)
        enddo
        enddo
        enddo
      endif
#endif

    !-----------------------------------------------------------------------
    !  ffts in y

      !$omp parallel do default(shared)  &
      !$omp private(i,j,k,rhsy,transy)
      kloop1:  &
      DO k=pk1a,pk2a
      do i=pi1a,pi2a

        do j=pj1a,pj2a
          rhsy(j)=cmplx(pgrid1(i,j,k)*d1(k),0.0)
        enddo

        transy=fft(rhsy)

        do j=pj1a,pj2a
#ifdef MPI
          cgrid1(i,j,k) = transy(j)
#else
          cgrid2(i,j,k) = transy(j)
#endif
        enddo

      enddo
      ENDDO  kloop1


#ifdef MPI
      !-----------------------------------------------------------------------
      !  COMM, Part 2:  gridA (cgrid1) to gridB (cgrid2)

      ! start recvs
      do n=1,npcomm(3)
        nsize = (npi2(3,n)-npi1(3,n)+1)*(npj2(3,n)-npj1(3,n)+1)*(npk2(3,n)-npk1(3,n)+1)
        nn = nplist(3,n)
        nitmp = (npi2(3,n)-npi1(3,n)+1)
        njtmp = (npj2(3,n)-npj1(3,n)+1)
        nktmp = (npk2(3,n)-npk1(3,n)+1)
        call mpi_irecv(precvb(1,1,1,n),nsize,MPI_COMPLEX,nn,nn,MPI_COMM_WORLD,req3(n),ierr)
      enddo

      ! start sends
      do n=1,npcomm(4)
        nitmp = (npi2(4,n)-npi1(4,n))+1
        njtmp = (npj2(4,n)-npj1(4,n))+1
        nktmp = (npk2(4,n)-npk1(4,n))+1
        nsize = nitmp*njtmp*nktmp
        nn = nplist(4,n)
        i1 = npi1(4,n)-1
        j1 = npj1(4,n)-1
        k1 = npk1(4,n)-1
        call prep_cmplx(cgrid1,psendb(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,pi1a,pi2a,pj1a,pj2a,pk1a,pk2a)
        call mpi_isend(psendb(1,1,1,n),nsize,MPI_COMPLEX,nn,myid,MPI_COMM_WORLD,req4(n),ierr)
      enddo

      ! data I already have:
      if( abs(ti1).lt.1e9 .and. abs(tj1).lt.1e9 .and. ttk1.lt.1e9 .and.  &
          abs(ti2).lt.1e9 .and. abs(tj2).lt.1e9 .and. ttk2.lt.1e9 )then
        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=ttk1,ttk2
        do j=tj1,tj2
        do i=ti1,ti2
          cgrid2(i,j,k) = cgrid1(i,j,k)
        enddo
        enddo
        enddo
      endif

      do nn=1,npcomm(3)
        call MPI_WAITANY(npcomm(3),req3(1:npcomm(3)),index,MPI_STATUS_IGNORE,ierr)
        n = index
        nitmp = (npi2(3,n)-npi1(3,n))+1
        njtmp = (npj2(3,n)-npj1(3,n))+1
        nktmp = (npk2(3,n)-npk1(3,n))+1
        nsize = nitmp*njtmp*nktmp
        i1 = npi1(3,n)-1
        j1 = npj1(3,n)-1
        k1 = npk1(3,n)-1
        call get_cmplx(cgrid2,precvb(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,pi1b,pi2b,pj1b,pj2b,pk1b,pk2b)
      enddo

#endif
    !-----------------------------------------------------------------------
    !  ffts in x

      !$omp parallel do default(shared)  &
      !$omp private(i,j,k,rhsx,transx)
      kloop2:  &
      DO k=pk1b,pk2b
      do j=pj1b,pj2b

        do i=pi1b,pi2b
          rhsx(i)=cgrid2(i,j,k)
        enddo

        transx=fft(rhsx)

        do i=pi1b,pi2b
#ifdef MPI
          cgrid2(i,j,k) = transx(i)
#else
          pdt(i,j,k) = transx(i)
#endif
        enddo

      enddo
      ENDDO  kloop2

#ifdef MPI
      !-----------------------------------------------------------------------
      !  COMM, Part 3:  gridB (cgrid2) to grid0 (pdt)

      ! start recvs
      do n=1,npcomm(5)
        nsize = (npi2(5,n)-npi1(5,n)+1)*(npj2(5,n)-npj1(5,n)+1)*(npk2(5,n)-npk1(5,n)+1)
        nn = nplist(5,n)
        call mpi_irecv(precvc(1,1,1,n),nsize,MPI_COMPLEX,nn,nn,MPI_COMM_WORLD,req5(n),ierr)
      enddo

      ! start sends
      do n=1,npcomm(6)
        nitmp = (npi2(6,n)-npi1(6,n))+1
        njtmp = (npj2(6,n)-npj1(6,n))+1
        nktmp = (npk2(6,n)-npk1(6,n))+1
        nsize = nitmp*njtmp*nktmp
        nn = nplist(6,n)
        i1 = npi1(6,n) - 1
        j1 = npj1(6,n) - 1
        k1 = npk1(6,n) - 1
        call prep_cmplx(cgrid2,psendc(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,pi1b,pi2b,pj1b,pj2b,pk1b,pk2b)
        call mpi_isend(psendc(1,1,1,n),nsize,MPI_COMPLEX,nn,myid,MPI_COMM_WORLD,req6(n),ierr)
      enddo

      ! data I already have:
      if( abs(ui1).lt.1e8 .and. abs(uj1).lt.1e8 .and. abs(uk1).lt.1e8 .and.  &
          abs(ui2).lt.1e8 .and. abs(uj2).lt.1e8 .and. abs(uk2).lt.1e8 )then

        i1 = -myi1pp(myid) + 1
        j1 = -myj1pp(myid) + 1

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=uk1,uk2
        do j=uj1,uj2
        do i=ui1,ui2
          pdt(i1+i,j1+j,k) = cgrid2(i,j,k)
        enddo
        enddo
        enddo

      endif

      do nn=1,npcomm(5)
        call MPI_WAITANY(npcomm(5),req5(1:npcomm(5)),index,MPI_STATUS_IGNORE,ierr)
        n = index
        nitmp = (npi2(5,n)-npi1(5,n))+1
        njtmp = (npj2(5,n)-npj1(5,n))+1
        nktmp = (npk2(5,n)-npk1(5,n))+1
        nsize = nitmp*njtmp*nktmp
        k1 = npk1(5,n) - 1
        i1 = npi1(5,n)-myi1pp(myid)
        j1 = npj1(5,n)-myj1pp(myid)
        call get_cmplx(pdt,precvc(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,ipb,ipe,jpb,jpe,kpb,kpe)
      enddo

#endif

    !-----------------------------------------------------------------------
    !  forward part of tridiagonal solver:

      ! save point (1,1)
      if(myid.eq.0)then
        !$omp parallel do default(shared)  &
        !$omp private(k)
        do k=1,nk
          deft2(k) = real(pdt(1,1,k))
        enddo
      endif

      k = 1

      !$omp parallel do default(shared)  &
      !$omp private(i,j,tem)
      do j=jpb,jpe
      do i=ipb,ipe
        tem = 1.0/cfb(i,j,1)
        lgbth(i,j,1) = -cfc(1)*tem
        lgbph(i,j,1) = pdt(i,j,1)*tem
      enddo
      enddo


      kloop3:  &
      DO k=2,(nk-1)

        !$omp parallel do default(shared)  &
        !$omp private(i,j,temc)
        do j=jpb,jpe
        do i=ipb,ipe
          temc = 1.0/(cfa(k)*lgbth(i,j,k-1)+cfb(i,j,k))
          lgbth(i,j,k) = -cfc(k)*temc
          lgbph(i,j,k) = (pdt(i,j,k)-cfa(k)*lgbph(i,j,k-1))*temc
        enddo
        enddo

      ENDDO  kloop3


      k = nk

      ! The bottom-left corner points are determined below; this code 
      ! ensures that temc is not zero.
      if(myid.eq.0) lgbth(1,1,nk-1) = (1.0-cfb(1,1,nk))/cfa(nk)

      !$omp parallel do default(shared)  &
      !$omp private(i,j,temc)
      do j=jpb,jpe
      do i=ipb,ipe
        temc = 1.0/(cfa(k)*lgbth(i,j,k-1)+cfb(i,j,k))
        lgbth(i,j,k) = -cfc(k)*temc
        lgbph(i,j,k) = (pdt(i,j,k)-cfa(k)*lgbph(i,j,k-1))*temc
        pdt(i,j,k) = lgbph(i,j,k)
      enddo
      enddo

      !-----------------------------------------------------------------------
      !!! backward part of tridiagonal solver:

      DO k=(nk-1),1,-1

        !$omp parallel do default(shared)  &
        !$omp private(i,j)
        do j=jpb,jpe
        do i=ipb,ipe
          pdt(i,j,k) = lgbth(i,j,k)*pdt(i,j,k+1)+lgbph(i,j,k)
        enddo
        enddo

      ENDDO

      if( myid.eq.0 )then
        r1(1) = 0.0
        pdt(1,1,1) = 0.0

        r1(2) = (deft2(1)-cfb(1,1,1)*r1(1))/cfc(1)
       pdt(1,1,2) = cmplx( r1(2) , 0.0 )

        do k=2,(nk-1)
          r1(k+1) = (deft2(k)-cfa(k)*r1(k-1)-cfb(1,1,k)*r1(k))/cfc(k)
          pdt(1,1,k+1) = cmplx( r1(k+1) , 0.0 )
        enddo
      endif


#ifdef MPI
      !-----------------------------------------------------------------------
      !  COMM, Part 4:  grid0 (pdt) to gridB (cgrid2)

      call MPI_WAITALL(npcomm(6),req6(1:npcomm(6)),status6,ierr)

      ! start recvs
      do n=1,npcomm(6)
        nsize = (npi2(6,n)-npi1(6,n)+1)*(npj2(6,n)-npj1(6,n)+1)*(npk2(6,n)-npk1(6,n)+1)
        nn = nplist(6,n)
        call mpi_irecv(precvc(1,1,1,n),nsize,MPI_COMPLEX,nn,nn,MPI_COMM_WORLD,req6(n),ierr)
      enddo

      ! start sends
      do n=1,npcomm(5)
        nitmp = (npi2(5,n)-npi1(5,n))+1
        njtmp = (npj2(5,n)-npj1(5,n))+1
        nktmp = (npk2(5,n)-npk1(5,n))+1
        nsize = nitmp*njtmp*nktmp
        nn = nplist(5,n)
        i1 = npi1(5,n)-myi1pp(myid)
        j1 = npj1(5,n)-myj1pp(myid)
        k1 = npk1(5,n) - 1
        call prep_cmplx(pdt,psendc(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,ipb,ipe,jpb,jpe,kpb,kpe)
        call mpi_isend(psendc(1,1,1,n),nsize,MPI_COMPLEX,nn,myid,MPI_COMM_WORLD,req5(n),ierr)
      enddo


      ! data I already have:
      if( abs(ui1).lt.1e8 .and. abs(uj1).lt.1e8 .and. abs(uk1).lt.1e8 .and.  &
          abs(ui2).lt.1e8 .and. abs(uj2).lt.1e8 .and. abs(uk2).lt.1e8 )then

        i1 = (ui1-myi1pp(myid)) - ui1 + 1
        j1 = (uj1-myj1pp(myid)) - uj1 + 1

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=uk1,uk2
        do j=uj1,uj2
        do i=ui1,ui2
          cgrid2(i,j,k) = pdt(i1+i,j1+j,k)
        enddo
        enddo
        enddo

      endif

      do nn=1,npcomm(6)
        call MPI_WAITANY(npcomm(6),req6(1:npcomm(6)),index,MPI_STATUS_IGNORE,ierr)
        n = index
        nitmp = (npi2(6,n)-npi1(6,n))+1
        njtmp = (npj2(6,n)-npj1(6,n))+1
        nktmp = (npk2(6,n)-npk1(6,n))+1
        nsize = nitmp*njtmp*nktmp
        i1 = npi1(6,n) - 1
        j1 = npj1(6,n) - 1
        k1 = npk1(6,n) - 1
        call get_cmplx(cgrid2,precvc(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,pi1b,pi2b,pj1b,pj2b,pk1b,pk2b)
      enddo

#endif

      !---------------------------------------------
      ! reverse fourier transform in x dir:

      !$omp parallel do default(shared)  &
      !$omp private(i,j,k,rhsx,transx)
      kloop4:  &
      DO k=pk1b,pk2b
      do j=pj1b,pj2b

        do i=pi1b,pi2b
#ifdef MPI
          rhsx(i)=cgrid2(i,j,k)
#else
          rhsx(i)=pdt(i,j,k)
#endif
        enddo

        transx=fft(rhsx,inv=.true.)

        do i=pi1b,pi2b
#ifdef MPI
          cgrid2(i,j,k) = transx(i)
#else
          cgrid1(i,j,k) = transx(i)
#endif
        enddo

      enddo
      ENDDO  kloop4


#ifdef MPI
      !-----------------------------------------------------------------------
      !  COMM, Part 5:  gridB (cgrid2) to gridA (cgrid1)

      call MPI_WAITALL(npcomm(4),req4(1:npcomm(4)),status4,ierr)

      ! start recvs
      do n=1,npcomm(4)
        nsize = (npi2(4,n)-npi1(4,n)+1)*(npj2(4,n)-npj1(4,n)+1)*(npk2(4,n)-npk1(4,n)+1)
        nn = nplist(4,n)
        call mpi_irecv(precvb(1,1,1,n),nsize,MPI_COMPLEX,nn,nn,MPI_COMM_WORLD,req4(n),ierr)
      enddo

      ! start sends
      do n=1,npcomm(3)
        nitmp = (npi2(3,n)-npi1(3,n))+1
        njtmp = (npj2(3,n)-npj1(3,n))+1
        nktmp = (npk2(3,n)-npk1(3,n))+1
        nsize = nitmp*njtmp*nktmp
        nn = nplist(3,n)
        i1 = npi1(3,n)-1
        j1 = npj1(3,n)-1
        k1 = npk1(3,n)-1
        call prep_cmplx(cgrid2,psendb(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,pi1b,pi2b,pj1b,pj2b,pk1b,pk2b)
        call mpi_isend(psendb(1,1,1,n),nsize,MPI_COMPLEX,nn,myid,MPI_COMM_WORLD,req3(n),ierr)
      enddo

      ! data I already have:
      if( abs(ti1).lt.1e9 .and. abs(tj1).lt.1e9 .and. abs(ttk1).lt.1e9 .and.  &
          abs(ti2).lt.1e9 .and. abs(tj2).lt.1e9 .and. abs(ttk2).lt.1e9 )then
        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=ttk1,ttk2
        do j=tj1,tj2
        do i=ti1,ti2
          cgrid1(i,j,k) = cgrid2(i,j,k)
        enddo
        enddo
        enddo
      endif

      do nn=1,npcomm(4)
        call MPI_WAITANY(npcomm(4),req4(1:npcomm(4)),index,MPI_STATUS_IGNORE,ierr)
        n = index
        nitmp = (npi2(4,n)-npi1(4,n))+1
        njtmp = (npj2(4,n)-npj1(4,n))+1
        nktmp = (npk2(4,n)-npk1(4,n))+1
        nsize = nitmp*njtmp*nktmp
        i1 = npi1(4,n)-1
        j1 = npj1(4,n)-1
        k1 = npk1(4,n)-1
        call get_cmplx(cgrid1,precvb(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,pi1a,pi2a,pj1a,pj2a,pk1a,pk2a)
      enddo

#endif

      !-----------------------------------------------------------------------
      !  reverse ffts in y:

      !$omp parallel do default(shared)  &
      !$omp private(i,j,k,rhsy,transy)
      kloop5:  &
      DO k=pk1a,pk2a
      do i=pi1a,min(nx,pi2a)

        do j=pj1a,pj2a
          rhsy(j)=cgrid1(i,j,k)
        enddo

        transy=fft(rhsy,inv=.true.)

#ifdef MPI
        do j=pj1a,pj2a
          pgrid1(i,j,k) = real(transy(j))*d2(k)
        enddo
#else
        do j=1,nj
          ppi(i,j,k) = real(transy(j))*d2(k)
        enddo
#endif

      enddo
      ENDDO  kloop5


#ifdef MPI
      !-----------------------------------------------------------------------
      !  COMM, Part 6:  gridA (pgrid1) to grid0 (ppi)

      call MPI_WAITALL(npcomm(2),req2(1:npcomm(2)),status2,ierr)

      ! start recvs
      do n=1,npcomm(2)
        nsize = (npi2(2,n)-npi1(2,n)+1)*(npj2(2,n)-npj1(2,n)+1)*(npk2(2,n)-npk1(2,n)+1)
        nn = nplist(2,n)
        call mpi_irecv(precva(1,1,1,n),nsize,MPI_REAL,nn,nn,MPI_COMM_WORLD,req2(n),ierr)
      enddo

      ! start sends
      do n=1,npcomm(1)
        nitmp = (npi2(1,n)-npi1(1,n))+1
        njtmp = (npj2(1,n)-npj1(1,n))+1
        nktmp = (npk2(1,n)-npk1(1,n))+1
        nsize = nitmp*njtmp*nktmp
        nn = nplist(1,n)
        i1 = npi1(1,n)-1
        j1 = npj1(1,n)-1
        k1 = npk1(1,n)-1
        call prep_real(pgrid1,psenda(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,pi1a,pi2a,pj1a,pj2a,pk1a,pk2a)
        call mpi_isend(psenda(1,1,1,n),nsize,MPI_REAL,nn,myid,MPI_COMM_WORLD,req1(n),ierr)
      enddo

      ! data I already have:
      if( abs(si1).lt.1e9 .and. abs(sj1).lt.1e9 .and. abs(ssk1).lt.1e9 .and.  &
          abs(si2).lt.1e9 .and. abs(sj2).lt.1e9 .and. abs(ssk2).lt.1e9 )then

        i1 = (si1-myi1p(myid)) - si1 + 1
        j1 = (sj1-myj1p(myid)) - sj1 + 1

        !$omp parallel do default(shared)  &
        !$omp private(i,j,k)
        do k=ssk1,ssk2
        do j=sj1,sj2
        do i=si1,si2
          ppi(i1+i,j1+j,k) = pgrid1(i,j,k)
        enddo
        enddo
        enddo

      endif

      do nn=1,npcomm(2)
        call MPI_WAITANY(npcomm(2),req2(1:npcomm(2)),index,MPI_STATUS_IGNORE,ierr)
        n = index
        nitmp = (npi2(2,n)-npi1(2,n))+1
        njtmp = (npj2(2,n)-npj1(2,n))+1
        nktmp = (npk2(2,n)-npk1(2,n))+1
        nsize = nitmp*njtmp*nktmp
        i1 = npi1(2,n)-myi1p(myid)
        j1 = npj1(2,n)-myj1p(myid)
        k1 = npk1(2,n) - 1
        call get_real(ppi,precva(1,1,1,n),i1,j1,k1,nitmp,njtmp,nktmp,ib,ie,jb,je,kb,ke)
      enddo

!-----------------------------------------------------------------------

      ! wait for all sends to complete:
      if(npcomm(8).ge.1)then
        call MPI_WAITALL(npcomm(8),req8(1:npcomm(8)),status8(1:mpi_status_size,1:npcomm(8)),ierr)
      endif
      if(npcomm(5).ge.1)then
        call MPI_WAITALL(npcomm(5),req5(1:npcomm(5)),status5(1:mpi_status_size,1:npcomm(5)),ierr)
      endif
      if(npcomm(3).ge.1)then
        call MPI_WAITALL(npcomm(3),req3(1:npcomm(3)),status3(1:mpi_status_size,1:npcomm(3)),ierr)
      endif
      if(npcomm(1).ge.1)then
        call MPI_WAITALL(npcomm(1),req1(1:npcomm(1)),status1(1:mpi_status_size,1:npcomm(1)),ierr)
      endif
#endif

!-----------------------------------------------------------------------
!  All done.

      if(timestats.ge.1) time_poiss=time_poiss+mytime()

      end subroutine poiss

#ifdef MPI
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    subroutine prep_real(a,psenda,i1,j1,k1,nitmp,njtmp,nktmp,ib,ie,jb,je,kb,ke)

    implicit none

    integer, intent(in) :: nitmp,njtmp,nktmp,i1,j1,k1,ib,ie,jb,je,kb,ke
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: a
    real, intent(inout), dimension(nitmp,njtmp,nktmp) :: psenda

    integer :: i,j,k

    !$omp parallel do default(shared)  &
    !$omp private(i,j,k)
    do k=1,nktmp
    do j=1,njtmp
    do i=1,nitmp
      psenda(i,j,k) = a(i1+i,j1+j,k1+k)
    enddo
    enddo
    enddo

    end subroutine prep_real

  !---------------------------------------------------------------------------

    subroutine prep_real_mirror(a,psenda,i1,j1,k1,nitmp,njtmp,nktmp,ib,ie,jb,je,kb,ke)

    implicit none

    integer, intent(in) :: nitmp,njtmp,nktmp,i1,j1,k1,ib,ie,jb,je,kb,ke
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: a
    real, intent(inout), dimension(nitmp,njtmp,nktmp) :: psenda

    integer :: i,j,k

    !$omp parallel do default(shared)  &
    !$omp private(i,j,k)
    do k=1,nktmp
    do j=1,njtmp
    do i=1,nitmp
      psenda(i,j,k) = a(i1-i,j1+j,k1+k)
    enddo
    enddo
    enddo

    end subroutine prep_real_mirror

  !---------------------------------------------------------------------------

    subroutine get_real(a,precva,i1,j1,k1,nitmp,njtmp,nktmp,ib,ie,jb,je,kb,ke)

    implicit none

    integer, intent(in) :: nitmp,njtmp,nktmp,i1,j1,k1,ib,ie,jb,je,kb,ke
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: a
    real, intent(in), dimension(nitmp,njtmp,nktmp) :: precva

    integer :: i,j,k

    !$omp parallel do default(shared)  &
    !$omp private(i,j,k)
    do k=1,nktmp
    do j=1,njtmp
    do i=1,nitmp
      a(i1+i,j1+j,k1+k) = precva(i,j,k)
    enddo
    enddo
    enddo

    end subroutine get_real

  !---------------------------------------------------------------------------

    subroutine prep_cmplx(a,psenda,i1,j1,k1,nitmp,njtmp,nktmp,ib,ie,jb,je,kb,ke)

    implicit none

    integer, intent(in) :: nitmp,njtmp,nktmp,i1,j1,k1,ib,ie,jb,je,kb,ke
    complex, intent(in), dimension(ib:ie,jb:je,kb:ke) :: a
    complex, intent(inout), dimension(nitmp,njtmp,nktmp) :: psenda

    integer :: i,j,k

    !$omp parallel do default(shared)  &
    !$omp private(i,j,k)
    do k=1,nktmp
    do j=1,njtmp
    do i=1,nitmp
      psenda(i,j,k) = a(i1+i,j1+j,k1+k)
    enddo
    enddo
    enddo

    end subroutine prep_cmplx

  !---------------------------------------------------------------------------

    subroutine get_cmplx(a,precva,i1,j1,k1,nitmp,njtmp,nktmp,ib,ie,jb,je,kb,ke)

    implicit none

    integer, intent(in) :: nitmp,njtmp,nktmp,i1,j1,k1,ib,ie,jb,je,kb,ke
    complex, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: a
    complex, intent(in), dimension(nitmp,njtmp,nktmp) :: precva

    integer :: i,j,k

    !$omp parallel do default(shared)  &
    !$omp private(i,j,k)
    do k=1,nktmp
    do j=1,njtmp
    do i=1,nitmp
      a(i1+i,j1+j,k1+k) = precva(i,j,k)
    enddo
    enddo
    enddo

    end subroutine get_cmplx
#endif

  END MODULE poiss_module

