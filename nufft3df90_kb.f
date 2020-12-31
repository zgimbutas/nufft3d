c       c Copyright (C) 2004-2009: Leslie Greengard and June-Yub Lee 
cc Contact: greengard@cims.nyu.edu
cc 
cc This software is being released under a FreeBSD license
cc (see license.txt in this directory). 
c
c  NUFFT 1.3 release notes:
c
c  These codes are asymptotically fast (O(N log N)), but not optimized.
c
c  1) We initialize the FFT on every call.
c
c  2) We do not precompute the exponentials involved in "fast Gaussian
c  gridding".
c
c  3) We do not block structure the code so that irregularly placed points
c  are interpolated (gridded) in a cache-aware fashion.
c
c  4) We use the Netlib FFT library (www.netlib.org) 
c     rather than the state of the art FFTW package (www.fftw.org).
c
c  Different applications have different needs, and we have chosen
c  to provide the simplest code as a reasonable efficient template.
c
c**********************************************************************
        subroutine nufft3d_kb_param(ms,eps,nf1,beta,nspread)
        implicit real *8 (a-h,o-z)
c        
        done=1
        pi=4*atan(done)
c
        rat = 2.5d0
        if( eps .le. 1d-2 ) nspread = 2
        if( eps .le. 1d-4 ) nspread = 3
        if( eps .le. 1d-6 ) nspread = 4
        if( eps .le. 1d-8 ) nspread = 5
        if( eps .le. 1d-10) nspread = 6
        if( eps .le. 1d-12) nspread = 7
        if( eps .le. 1d-14) nspread = 8
        if( eps .le. 1d-16) nspread = 9
        if( eps .le. 1d-18) nspread = 10
        if( eps .le. 1d-20) nspread = 11
        if( eps .le. 1d-22) nspread = 12
        if( eps .le. 1d-24) nspread = 13
        if( eps .le. 1d-26) nspread = 14
        if( eps .le. 1d-28) nspread = 15
        if( eps .le. 1d-30) nspread = 16
        if( eps .le. 1d-32) nspread = 17
        if( eps .le. 1d-34) nspread = 18
c
        nf1 = rat*ms
        if (2*nspread.gt.nf1) then
        nf1 = next235(2d0*nspread) 
        endif 
c
        hx = 2*pi/nf1
c
        beta = (2-1.0d0/rat)*pi
c
        return
        end
c
c
c
c
c
        subroutine nufft3d_kb_fm_init(nf1,beta,nspread,ms,fm)
        implicit real *8 (a-h,o-z)
        real *8 fm(0:ms/2)

        done=1
        pi=4*atan(done)

        call i0eva(beta*nspread,fc)

        k1 = 0
        cross1 = 1
        tc = nspread * sqrt(beta**2-(2*pi*k1/dble(nf1))**2)
        call i0eva(tc,cross)
        cross = cross / fc * pi * cross1
        cross = 1/cross
        fm(0) = cross 
        
        do k1 = 1, (ms-1)/2
c        cross1 = -cross1
        tc = nspread * sqrt(beta**2-(2*pi*k1/dble(nf1))**2)
        call i0eva(tc,cross)        
        cross = cross / fc * pi * cross1
        cross = 1/cross
        fm(k1) = cross
        enddo

        if (ms/2*2.eq.ms) then
        k1=ms/2
c        cross1 = -cross1
        tc = nspread * sqrt(beta**2-(2*pi*k1/dble(nf1))**2)
        call i0eva(tc,cross)        
        cross = cross / fc * pi * cross1
        cross = 1/cross
        fm(ms/2) = cross
        endif
c
        return
        end
c
c
c
c
c
        subroutine nufft3d_kb_xc_init_slow(nf1,beta,nspread,nj,xj,xc)
        implicit real *8 (a-h,o-z)
        real *8 xj(nj)
        real *8 xc(-nspread:nspread,nj)

        done=1
        pi=4*atan(done)

        hx=2*pi/nf1

        call i0eva(beta*nspread,fc)

C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(j,jb1,diff1)
C$OMP$PRIVATE(k1,tc,args,vals) 
        do j = 1,nj

        jb1 = floor((xj(j)+0)/hx)
        diff1 = (xj(j)+0)/hx - jb1
        jb1 = mod(jb1, nf1)
        if (jb1.lt.0) jb1=jb1+nf1

        do k1 = -nspread+1,nspread
        tc = sqrt(nspread**2-(-k1+diff1)**2)
c        
c        if( tc .ne. 0 ) xc(k1,j) = sinh(beta*tc)/tc
c        if( tc .ne. 0 ) xc(k1,j) = (exp(beta*tc)-exp(-beta*tc))/2/tc
c
        if( tc .ne. 0 ) then
        ec = exp(beta*tc)
        xc(k1,j) = (ec-1/ec)/(2*tc)
        endif

        if( tc .eq. 0 ) xc(k1,j) = 1

        xc(k1,j)=xc(k1,j)/fc         
        enddo
        xc(-nspread,j)=0
         
        enddo
C$OMP END PARALLEL DO

c       
        return
        end
c
c
c
c
c
        subroutine nufft3d_kb_xc_init(nf1,beta,nspread,nj,xj,xc)
        implicit real *8 (a-h,o-z)
        real *8 xj(nj)
        real *8 xc(-nspread:nspread,nj)
        real *8 args(-nspread:nspread)
        real *8 vals(-nspread:nspread)
        
        done=1
        pi=4*atan(done)

        hx=2*pi/nf1

        call i0eva(beta*nspread,fc)
        fcinv = 1/fc
        
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(j,jb1,diff1)
C$OMP$PRIVATE(k1,tc,args,vals) 
        do j = 1,nj

        jb1 = floor((xj(j)+0)/hx)
        diff1 = (xj(j)+0)/hx - jb1
        jb1 = mod(jb1, nf1)
        if (jb1.lt.0) jb1=jb1+nf1

        do k1 = -nspread+1,nspread
        tc = sqrt(nspread**2-(-k1+diff1)**2)
        args(k1) = tc
        enddo
        args(-nspread) = 0
        do k1 = -nspread+1,nspread       
        vals(k1) = exp(beta*args(k1))
        enddo
        do k1 = -nspread+1,nspread
        xc(k1,j) = (vals(k1)-1/vals(k1))/(2*args(k1))
        if( args(k1) .eq. 0 ) xc(k1,j) = 1
        xc(k1,j)=xc(k1,j)*fcinv
        enddo
        xc(-nspread,j)=0
         
        enddo
C$OMP END PARALLEL DO

c       
        return
        end
c
c
c
c
c**********************************************************************
c
c
c
c
      subroutine nufft3dkb0(nj,eps,ms,mt,mu,lused)
      implicit real *8 (a-h,o-z)

      call nufft3d_kb_param(ms,eps,nf1,beta,nspread)
      call nufft3d_kb_param(mt,eps,nf2,beta,nspread)
      call nufft3d_kb_param(mu,eps,nf3,beta,nspread)
        
      lused = 5 + (ms/2+1) + (mt/2+1) + (mu/2+1) + 3*(2*nspread+1)*nj

      return
      end
c
c
c
c
      subroutine nufft3dkbi(nj,xj,yj,zj,eps,ms,mt,mu,ier,w,lw,lused)
      implicit real *8 (a-h,o-z)
      real*8 w(lw),xj(nj),yj(nj),zj(nj)

      ier=0

      if( lw .lt. 4) then
      ier=1
      return
      endif

      call nufft3d_kb_param(ms,eps,nf1,beta,nspread)
      call nufft3d_kb_param(mt,eps,nf2,beta,nspread)
      call nufft3d_kb_param(mu,eps,nf3,beta,nspread)
        
      w(1)=nf1
      w(2)=nf2
      w(3)=nf3
      w(4)=beta
      w(5)=nspread
      iw1=1+5
      iw2=iw1+(ms/2+1)
      iw3=iw2+(mt/2+1)
      iw4=iw3+(mu/2+1)
      iw5=iw4+(2*nspread+1)*nj
      iw6=iw5+(2*nspread+1)*nj
      iw7=iw6+(2*nspread+1)*nj
      lused = 5 + (ms/2+1) + (mt/2+1) + (mu/2+1) + 3*(2*nspread+1)*nj

      if( lused .gt. lw ) then
      ier=1
      return
      endif

      call nufft3d_kb_fm_init(nf1,beta,nspread,ms,w(iw1))
      call nufft3d_kb_fm_init(nf2,beta,nspread,mt,w(iw2))
      call nufft3d_kb_fm_init(nf3,beta,nspread,mu,w(iw3))
      call nufft3d_kb_xc_init(nf1,beta,nspread,nj,xj,w(iw4))
      call nufft3d_kb_xc_init(nf2,beta,nspread,nj,yj,w(iw5))
      call nufft3d_kb_xc_init(nf3,beta,nspread,nj,zj,w(iw6))

      return
      end
c
c
c
c
      subroutine nufft3d1f90kbw(nj,xj,yj,zj,cj,iflag,eps,
     $     ms,mt,mu,fk,ier,w)
      implicit real *8 (a-h,o-z)
      real*8 w(*),xj(nj),yj(nj),zj(nj)

      nf1=w(1)
      nf2=w(2)
      nf3=w(3)
      beta=w(4)
      nspread=w(5)
      iw1=1+5
      iw2=iw1+(ms/2+1)
      iw3=iw2+(mt/2+1)
      iw4=iw3+(mu/2+1)
      iw5=iw4+(2*nspread+1)*nj
      iw6=iw5+(2*nspread+1)*nj
      iw7=iw6+(2*nspread+1)*nj
      lused = 5 + (ms/2+1) + (mt/2+1) + (mu/2+1) + 3*(2*nspread+1)*nj

      call nufft3d1f90_kb(nj,xj,yj,zj,cj,iflag,eps,ms,mt,mu,fk,ier,
     $   nf1,nf2,nf3,beta,nspread,
     $   w(iw4),w(iw5),w(iw6),w(iw1),w(iw2),w(iw3))
      
      return
      end
c
c
c
c
      subroutine nufft3d2f90kbw(nj,xj,yj,zj,cj,iflag,eps,
     $     ms,mt,mu,fk,ier,w)
      implicit real *8 (a-h,o-z)
      real*8 w(*),xj(nj),yj(nj),zj(nj)
        
      nf1=w(1)
      nf2=w(2)
      nf3=w(3)
      beta=w(4)
      nspread=w(5)
      iw1=1+5
      iw2=iw1+(ms/2+1)
      iw3=iw2+(mt/2+1)
      iw4=iw3+(mu/2+1)
      iw5=iw4+(2*nspread+1)*nj
      iw6=iw5+(2*nspread+1)*nj
      iw7=iw6+(2*nspread+1)*nj
      lused = 5 + (ms/2+1) + (mt/2+1) + (mu/2+1) + 3*(2*nspread+1)*nj

      call nufft3d2f90_kb(nj,xj,yj,zj,cj,iflag,eps,ms,mt,mu,fk,ier,
     $   nf1,nf2,nf3,beta,nspread,
     $   w(iw4),w(iw5),w(iw6),w(iw1),w(iw2),w(iw3))
      
      return
      end
c
c
c
c
**********************************************************************
      subroutine nufft3d1f90_kb
     $     (nj,xj,yj,zj,cj, iflag,eps, ms,mt,mu,fk,ier,
     $      nf1,nf2,nf3,beta,nspread,xc,yc,zc,fm1,fm2,fm3)
      implicit real *8 (a-h,o-z)
      real*8 xj(nj),yj(nj),zj(nj)
      real *8 xc(-nspread:nspread,nj)
      real *8 yc(-nspread:nspread,nj)
      real *8 zc(-nspread:nspread,nj)
      real *8 fm1(0:ms/2),fm2(0:mt/2),fm3(0:mu/2)
      complex*16 cj(nj)
      complex*16 fk(-ms/2:(ms-1)/2,-mt/2:(mt-1)/2,-mu/2:(mu-1)/2)
c ----------------------------------------------------------------------
      parameter (pi=3.141592653589793238462643383279502884197d0)
      complex*16 cz,ccj,zz,c1,c2,c3
c ----------------------------------------------------------------------
      complex *16, allocatable :: fw(:,:,:)
      complex *16, allocatable :: tmp(:)
      real *8, allocatable :: iw1(:)
      real *8, allocatable :: iw2(:)
      real *8, allocatable :: iw3(:)
c----------------------------------------------------------------------
c
c     if (iflag .ge. 0) then
c
c                     1  nj
c     fk(k1,k2,k3) = -- SUM cj(j) exp(+i (k1,k2,k3) * (xj(j),yj(j),zj(j)) )   
c                    nj j=1                     
c                                   for -ms/2 <= k1 <= (ms-1)/2
c                                   for -mt/2 <= k2 <= (mt-1)/2
c                                   for -mu/2 <= k3 <= (mu-1)/2
c
c    else 
c
c                     1  nj
c     fk(k1,k2,k3) = -- SUM cj(j) exp(-i (k1,k2,k3) * (xj(j),yj(j),zj(j)) )   
c                    nj j=1                     
c                                   for -ms/2 <= k1 <= (ms-1)/2
c                                   for -mt/2 <= k2 <= (mt-1)/2
c                                   for -mu/2 <= k3 <= (mu-1)/2
c
c     References:
c
c     [DR] Fast Fourier transforms for nonequispaced data,
c          A. Dutt and V. Rokhlin, SIAM J. Sci. Comput. 14, 
c          1368-1383, 1993.
c
c     [GL] Accelerating the Nonuniform Fast Fourier Transform,
c          L. Greengard and J.-Y. Lee, SIAM Review 46, 443-454 (2004).
c
c ----------------------------------------------------------------------
c     INPUT:
c
c     nj     number of sources   (integer)
c     xj,yj,zj  location of sources (real *8)
c     cj     strengths of sources (complex *16)
c     iflag  determines sign of FFT (see above)
c     eps    precision request  (between 1.0d-33 and 1.0d-1)
c               recomended value is 1d-15 for double precision calculations
c     ms     number of Fourier modes computed (-ms/2 to (ms-1)/2 )
c     mt     number of Fourier modes computed (-mt/2 to (mt-1)/2 )
c     mu     number of Fourier modes computed (-mu/2 to (mu-1)/2 )
c
c     OUTPUT:
c
c     fk     Fourier transform values (3D complex *16 array)
c     ier    error return code
c   
c            ier = 0  => normal execution.
c            ier = 1  => precision eps requested is out of range.
c
c     The type 1 NUFFT proceeds in three steps (see [GL]).
c
c     1) spread data to oversampled regular mesh using convolution with
c        a Gaussian 
c     2) compute FFT on uniform mesh
c     3) deconvolve each Fourier mode independently
c          (mutiplying by Fourier transform of Gaussian).
c
c ----------------------------------------------------------------------
c
c     The oversampled regular mesh is defined by 
c
c     nf1 = rat*ms  points, where rat is the oversampling ratio.
c     nf2 = rat*mt  points, where rat is the oversampling ratio.
c     nf3 = rat*mu  points, where rat is the oversampling ratio.
c       
c     For simplicity, we set  
c
c         rat = 2 for eps > 1.0d-11
c         rat = 3 for eps <= 1.0d-11.
c
c     The Gaussian used for convolution is:
c
c        g(x) = exp(-x^2 / 4tau) 
c
c     It can be shown [DR] that the precision eps is achieved when
c
c     nspread = floor(-log(eps)/(pi*(rat-1d0)/(rat-.5d0)) + .5d0)
c     and tau is chosen as
c
c     tau = pi*lambda/(ms**2)
c     lambda = nspread/(rat(rat-0.5)).
c
c     Note that the Fourier transform of g(x) is
c
c     G(s) = exp(-s^2 tau) = exp(-pi*lambda s^2/ms^2)
c
c
c ----------------------------------------------------------------------
c     Fast Gaussian gridding is based on the following observation.
c
c     Let hx = 2*pi/nf1.    
c
c     For source (xj), let kb*hx denote the closest grid point and
c     let  kx*hx be a regular grid point within the spreading
c     distance. We can write
c
c     (xj) - kx*hx = kb*hx + diff*hx - kx*hx = diff*hx - (kx-kb)*hx
c
c     where diff = (xj)/hx - kb.
c
c     Let t1 = hx*hx/(4 tau) = pi/(nf1*nf1)/lambda*ms*ms
c                            = pi/lambda/(rat*rat)
c
c     exp(-( (xj) -kx*hx)**2 / 4 tau)
c         = exp(-pi/lamb/rat^2 *(diff - (kx-kb))**2)
c         = exp(-t1 *(diff - (kx-kb))**2)
c         = exp(-t1*diff**2) * exp(2*t1*diff)**k * exp(-t1*k**2)
c           where k = kx-kb.
c 
c     In 2D/3D, this decomposition is carried out in each dimension.
c************************************************************************
c     -------------------------------
c     Precision dependent parameters
c
c     rat is oversampling parameter
c     nspread is number of neighbors to which Gaussian gridding is
c     carried out.
c     -------------------------------
      ier = 0
      hx = 2*pi/nf1
      hy = 2*pi/nf2
      hz = 2*pi/nf3

c     -------------------------------
c     Compute workspace size and allocate
c     -------------------------------
      allocate( fw(0:(nf1-1), 0:(nf2-1), 0:(nf3-1)) )
      allocate( tmp(0:max(nf1,nf2,nf3)-1) )
        
      allocate( iw1(4*nf1+15) )
      allocate( iw2(4*nf2+15) )
      allocate( iw3(4*nf3+15) )
c       
c     ---------------------------------------------------------------
c     Precompute spreading constants and initialize fw
c     to hold one of the terms in fast Gaussian gridding.
c     ---------------------------------------------------------------
      call zffti(nf1,iw1)
      call zffti(nf2,iw2)
      call zffti(nf3,iw3)

c     ---------------------------------------------------------------
c     Precompute deconvolution constants
c     ---------------------------------------------------------------
       
c     ---------------------------------------------------------------
c     Initialize fine grid data to zero.
c     ---------------------------------------------------------------
      do k3 = 0, nf3-1
         do k2 = 0, nf2-1
            do k1 = 0, nf1-1
               fw(k1,k2,k3) = dcmplx(0.0d0, 0.0d0)
            enddo
         enddo
      enddo
c       
c     ---------------------------------------------------------------
c     Loop over sources (1,...,nj)
c
c     1. find closest mesh point (with periodic wrapping if necessary)
c     2. spread source data onto nearest nspread**2 grid points
c        using fast Gaussian gridding.
c
c     The following is a little hard to read because it takes
c     advantage of fast gridding and optimized to minimize the 
c     the number of multiplies in the inner loops.
c
c ---------------------------------------------------------------
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$ PRIVATE(j,k1,jb1,diff1,k2,jb2,diff2,k3,jb3,diff3)
C$OMP$ PRIVATE(jb1d,jb1u,c1,c2,c3,cross,cross1)
C$OMP$ PRIVATE(istart,jstart,kstart,ccj)
C$OMP$ reduction(+:fw)
      do j = 1, nj
         ccj = cj(j)/dble(nj)

         jb1 = floor((xj(j)+0)/hx)
         diff1 = (xj(j)+0)/hx - jb1
         jb1 = mod(jb1, nf1)
         if (jb1.lt.0) jb1=jb1+nf1

         jb2 = floor((yj(j)+0)/hy)
         diff2 = (yj(j)+0)/hy - jb2
         jb2 = mod(jb2, nf2)
         if (jb2.lt.0) jb2=jb2+nf2

         jb3 = floor((zj(j)+0)/hz)
         diff3 = (zj(j)+0)/hz - jb3
         jb3 = mod(jb3, nf3)
         if (jb3.lt.0) jb3=jb3+nf3

         jb1d = min(nspread-1, jb1)
         jb1u = min(nspread, nf1-jb1-1)
         do k3 = -nspread+1, nspread
            kstart = jb3+k3
            if(kstart.lt.0) then
               kstart = kstart + nf3
            elseif (kstart.ge.nf3) then
               kstart = kstart - nf3
            endif
            c3 = zc(k3,j)*ccj
            do k2 = -nspread+1, nspread
               jstart = jb2+k2
               if(jstart.lt.0) then
                  jstart = jstart + nf2
               elseif (jstart.ge.nf2) then
                  jstart = jstart - nf2
               endif
               c2 = yc(k2,j)*c3
               do k1 = -nspread+1, -jb1d-1
                  istart = (jb1+k1+nf1)
	          c1 = xc(k1,j)*c2
                  fw(istart,jstart,kstart)=fw(istart,jstart,kstart)+c1
               enddo
               do k1 = -jb1d, jb1u
                  istart = (jb1+k1)
  	          c1 = xc(k1,j)*c2
                  fw(istart,jstart,kstart)=fw(istart,jstart,kstart)+c1
               enddo
               do k1 = jb1u+1, nspread
                  istart = (jb1+k1-nf1)
	          c1 = xc(k1,j)*c2
                  fw(istart,jstart,kstart)=fw(istart,jstart,kstart)+c1
               enddo
            enddo
         enddo
      enddo
C$OMP END PARALLEL DO
c

c     ---------------------------------------------------------------
c     Compute 3D FFT and carry out deconvolution.
c 
c     ---------------------------------------------------------------
c
      do k3 = 0, nf3-1
         do k2 = 0, nf2-1 
            if (iflag .ge. 0) then
               call zfftb(nf1,fw(0,k2,k3),iw1)
            else
               call zfftf(nf1,fw(0,k2,k3),iw1)
            endif
         enddo
      enddo
c
      do k3 = 0, nf3-1 
         do k1 = 0, nf1-1
            do ii = 0, nf2-1
               tmp(ii) = fw(k1,ii,k3)
            enddo
            if (iflag .ge. 0) then
               call zfftb(nf2,tmp(0),iw2)
            else
               call zfftf(nf2,tmp(0),iw2)
            endif
            do ii = 0, nf2-1
               fw(k1,ii,k3) = tmp(ii)
            enddo
         enddo
      enddo
c       
      do k2 = 0, nf2-1 
         do k1 = 0, nf1-1
            do ii = 0, nf3-1
               tmp(ii) = fw(k1,k2,ii)
            enddo
            if (iflag .ge. 0) then
               call zfftb(nf3,tmp(0),iw3)
            else
               call zfftf(nf3,tmp(0),iw3)
            endif
            do ii = 0, nf3-1
               fw(k1,k2,ii) = tmp(ii)
            enddo
         enddo
      enddo
c       
c
      do k3 = -mu/2, (mu-1)/2
         j3 = mod(k3, nf3)
         if (j3 .lt. 0) j3=j3+nf3
         do k2 = -mt/2, (mt-1)/2
            j2 = mod(k2, nf2)
            if (j2 .lt. 0) j2=j2+nf2
            do k1 = -ms/2, (ms-1)/2
               j1 = mod(k1, nf1)
               if (j1 .lt. 0) j1=j1+nf1
               fk(k1,k2,k3) =
     $            fm1(abs(k1))*fm2(abs(k2))*fm3(abs(k3))*fw(j1,j2,j3)
            enddo
         enddo
      enddo
  
      return
      end
c
c
c
c
c
************************************************************************
      subroutine nufft3d2f90_kb
     $     (nj,xj,yj,zj,cj, iflag,eps, ms,mt,mu,fk,ier,
     $      nf1,nf2,nf3,beta,nspread,xc,yc,zc,fm1,fm2,fm3)
      implicit real *8 (a-h,o-z)
      real*8 xj(nj),yj(nj),zj(nj)
      real *8 xc(-nspread:nspread,nj)
      real *8 yc(-nspread:nspread,nj)
      real *8 zc(-nspread:nspread,nj)
      real *8 fm1(0:ms/2),fm2(0:mt/2),fm3(0:mu/2)
      complex*16 cj(nj)
      complex*16 fk(-ms/2:(ms-1)/2,-mt/2:(mt-1)/2,-mu/2:(mu-1)/2)
c ----------------------------------------------------------------------
      parameter (pi=3.141592653589793238462643383279502884197d0)
      complex*16 cz,ccj,zz,c1,c2,c3
c ----------------------------------------------------------------------
      complex *16, allocatable :: fw(:,:,:)
      complex *16, allocatable :: tmp(:)
      real *8, allocatable :: iw1(:)
      real *8, allocatable :: iw2(:)
      real *8, allocatable :: iw3(:)
c----------------------------------------------------------------------
c     if (iflag .ge. 0) then
c
c         (ms-1)/2 (mt-1)/2 (mu-1)/2
c    cj(j) = SUM SUM SUM fk(k1,k2,k3) exp(+i (k1,k2,k3) * (xj(j),yj(j),zj(j)))
c         k1=-ms/2 k2=-mt/2 k3=-mu/2             
c                                           for j = 1,...,nj
c     else
c
c         (ms-1)/2 (mt-1)/2 (mu-1)/2
c    cj(j) = SUM SUM SUM fk(k1,k2,k3) exp(-i (k1,k2,k3) * (xj(j),yj(j),zj(j)))
c         k1=-ms/2 k2=-mt/2 k3=-mu/2             
c                                           for j = 1,...,nj
c
c ----------------------------------------------------------------------
c     INPUT:
c
c     nj     number of output values   (integer)
c     xj,yj,zj  location of output values (real *8 arrays)
c     iflag  determines sign of FFT (see above)
c     eps    precision request  (between 1.0d-33 and 1.0d-1)
c               recomended value is 1d-15 for double precision calculations
c     ms     number of Fourier modes given (1st index)  [-ms/2:(ms-1)/2]
c     mt     number of Fourier modes given (2nd index)  [-mt/2:(mt-1)/2]
c     mu     number of Fourier modes given (2nd index)  [-mu/2:(mu-1)/2]
c     fk     Fourier coefficient values (complex *16 2D array)
c
c     OUTPUT:
c
c     cj     output values (complex *16 array)
c     ier    error return code
c   
c            ier = 0  => normal execution.
c            ier = 1  => precision eps requested is out of range.
c
c
c     The type 2 algorithm proceeds in three steps (see [GL]).
c
c     1) deconvolve (amplify) each Fourier mode first 
c     2) compute inverse FFT on uniform fine grid
c     3) spread data to regular mesh using Gaussian
c
c
c     See subroutine nufft3d1f90
c     for more comments on fast gridding and parameter selection.
c
************************************************************************
c     -------------------------------
c     Precision dependent parameters
c
c     rat is oversampling parameter
c     nspread is number of neighbors to which Gaussian gridding is
c     carried out.
c     -------------------------------
      ier = 0
      hx = 2*pi/nf1
      hy = 2*pi/nf2
      hz = 2*pi/nf3

c     -------------------------------
c     Compute workspace size and allocate
c     -------------------------------
      allocate( fw(0:(nf1-1), 0:(nf2-1), 0:(nf3-1)) )
      allocate( tmp(0:max(nf1,nf2,nf3)-1) )
        
      allocate( iw1(4*nf1+15) )
      allocate( iw2(4*nf2+15) )
      allocate( iw3(4*nf3+15) )
c       
c     ---------------------------------------------------------------
c     Precompute spreading constants and initialize fw
c     to hold one of the terms in fast Gaussian gridding.
c     ---------------------------------------------------------------
      call zffti(nf1,iw1)
      call zffti(nf2,iw2)
      call zffti(nf3,iw3)

c     ---------------------------------------------------------------
c     Precompute deconvolution constants
c     ---------------------------------------------------------------
        
c     ---------------------------------------------------------------
c     Initialize fine grid data to zero.
c     ---------------------------------------------------------------
      do k3 = 0, nf3-1
         do k2 = 0, nf2-1
            do k1 = 0, nf1-1
               fw(k1,k2,k3) = dcmplx(0.0d0, 0.0d0)
            enddo
         enddo
      enddo
c
c     ---------------------------------------------------------------
c     Deconvolve and compute inverse 3D FFT
c     ---------------------------------------------------------------

      do k3 = -mu/2, (mu-1)/2
         j3 = mod(k3, nf3)
         if (j3 .lt. 0) j3=j3+nf3
         do k2 = -mt/2, (mt-1)/2
            j2 = mod(k2, nf2)
            if (j2 .lt. 0) j2=j2+nf2
            do k1 = -ms/2, (ms-1)/2
               j1 = mod(k1, nf1)
               if (j1 .lt. 0) j1=j1+nf1
               fw(j1,j2,j3) =
     $            fm1(abs(k1))*fm2(abs(k2))*fm3(abs(k3))*fk(k1,k2,k3)
            enddo
         enddo
      enddo

      do k3 = 0, nf3-1
         do k2 = 0, nf2-1 
            if (iflag .ge. 0) then
               call zfftb(nf1,fw(0,k2,k3),iw1)
            else
               call zfftf(nf1,fw(0,k2,k3),iw1)
            endif
         enddo
      enddo
c
      do k3 = 0, nf3-1 
         do k1 = 0, nf1-1
            do ii = 0, nf2-1
               tmp(ii) = fw(k1,ii,k3)
            enddo
            if (iflag .ge. 0) then
               call zfftb(nf2,tmp(0),iw2)
            else
               call zfftf(nf2,tmp(0),iw2)
            endif
            do ii = 0, nf2-1
               fw(k1,ii,k3) = tmp(ii)
            enddo
         enddo
      enddo
c       
      do k2 = 0, nf2-1 
         do k1 = 0, nf1-1
            do ii = 0, nf3-1
               tmp(ii) = fw(k1,k2,ii)
            enddo
            if (iflag .ge. 0) then
               call zfftb(nf3,tmp(0),iw3)
            else
               call zfftf(nf3,tmp(0),iw3)
            endif
            do ii = 0, nf3-1
               fw(k1,k2,ii) = tmp(ii)
            enddo
         enddo
      enddo
c       
c
c       
c
c     ---------------------------------------------------------------
c     Loop over target points (1,...,nj)
c
c     1. find closest mesh point (with periodic wrapping if needed)
c     2. spread source data onto nearest nspread grid points
c        using fast Gaussian gridding.
c
c     The following is a little hard to read because it takes
c     advantage of fast gridding and optimized to minimize the 
c     the number of multiplies in the inner loops.
c     ---------------------------------------------------------------
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$ PRIVATE(j,k1,k2,k3,jb1,diff1,jb2,diff2,jb3,diff3)
C$OMP$ PRIVATE(jb1d,jb1u,c1,c2,c3,cross,cross1,jstart,kstart)
      do j = 1, nj
         cj(j) = dcmplx(0d0,0d0)
        
         jb1 = floor((xj(j)+0)/hx)
         diff1 = (xj(j)+0)/hx - jb1
         jb1 = mod(jb1, nf1)
         if (jb1.lt.0) jb1=jb1+nf1

         jb2 = floor((yj(j)+0)/hy)
         diff2 = (yj(j)+0)/hy - jb2
         jb2 = mod(jb2, nf2)
         if (jb2.lt.0) jb2=jb2+nf2

         jb3 = floor((zj(j)+0)/hz)
         diff3 = (zj(j)+0)/hz - jb3
         jb3 = mod(jb3, nf3)
         if (jb3.lt.0) jb3=jb3+nf3

         jb1d = min(nspread-1, jb1)
         jb1u = min(nspread, nf1-jb1-1)
         do k3 = -nspread+1, nspread
            kstart = jb3+k3
            if(kstart.lt.0) then
               kstart = kstart + nf3
            elseif (kstart.ge.nf3) then
               kstart = kstart - nf3
            endif
            c3 = dcmplx(0d0, 0d0)
            do k2 = -nspread+1, nspread
               jstart = jb2+k2
               if (jstart.lt.0) then
                  jstart = jstart + nf2
               elseif (jstart.ge.nf2) then
                  jstart = jstart - nf2
               endif
               c2 = dcmplx(0d0, 0d0)
               do k1 = -nspread+1, -jb1d-1
                  c1 = fw(k1+nf1+jb1,jstart,kstart)
                  c2 = c2 + xc(k1,j)*c1
               enddo
               do k1 = -jb1d, jb1u
                  c1 = fw(k1+jb1,jstart,kstart)
                  c2 = c2 + xc(k1,j)*c1
               enddo
               do k1 = jb1u+1, nspread
                  c1 = fw(k1-nf1+jb1,jstart,kstart)
                  c2 = c2 + xc(k1,j)*c1
               enddo
               c3 = c3 + yc(k2,j)*c2
            enddo
            cj(j) = cj(j) + zc(k3,j)*c3
         enddo
      enddo
C$OMP END PARALLEL DO

      return
      end
c
c
c
c
c
