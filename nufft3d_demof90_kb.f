cc Copyright (C) 2004-2009: Leslie Greengard and June-Yub Lee 
cc Contact: greengard@cims.nyu.edu
cc 
cc This program is free software; you can redistribute it and/or modify 
cc it under the terms of the GNU General Public License as published by 
cc the Free Software Foundation; either version 2 of the License, or 
cc (at your option) any later version.  This program is distributed in 
cc the hope that it will be useful, but WITHOUT ANY WARRANTY; without 
cc even the implied warranty of MERCHANTABILITY or FITNESS FOR A 
cc PARTICULAR PURPOSE.  See the GNU General Public License for more 
cc details. You should have received a copy of the GNU General Public 
cc License along with this program; 
cc if not, see <http://www.gnu.org/licenses/>.
cc
      program testfft
cc      implicit none
      implicit real *8 (a-h,o-z)
c
      integer i,ier,iflag,j,k1,k2,k3,mx,ms,mt,mu,n1,n2,n3,nj,nk
      parameter (mx=10 000 000)
      real*8 xj(mx),yj(mx),zj(mx)
      real *8 sk(mx),tk(mx),uk(mx)
      real*8 err,pi,eps,salg,ealg
      real*8 t0,t1,t2,second,omp_get_wtime
      parameter (pi=3.141592653589793238462643383279502884197d0)
cc      complex*16 cj(mx),cj0(mx),cj1(mx)
cc      complex*16 fk0(mx),fk1(mx)
      complex*16, allocatable :: cj(:),cj0(:),cj1(:)
      complex*16, allocatable :: fk0(:),fk1(:)
      real *8, allocatable :: w(:)

        allocate(cj(mx))
        allocate(cj0(mx))
        allocate(cj1(mx))

        allocate(fk0(mx))
        allocate(fk1(mx))

        allocate(w(3*mx+3*15*mx))
        lw = 3*mx+3*15*mx
c
c     --------------------------------------------------
c     create some test data
c     --------------------------------------------------
c
      ms = 24*2
      mt = 16*2
      mu = 18*2
      n1 = 16*2
      n2 = 18*2
      n3 = 24*2
      nj = n1*n2*n3
      do k3 = -n3/2, (n3-1)/2
         do k2 = -n2/2, (n2-1)/2
            do k1 = -n1/2, (n1-1)/2
               j =  1 + (k1+n1/2+1) + (k2+n2/2)*n1 + (k3+n3/2)*n1*n2
               xj(j) = pi*dcos(-pi*k1/n1)
               yj(j) = pi*dcos(-pi*k2/n2)
               zj(j) = pi*dcos(-pi*k3/n3)
               cj(j) = dcmplx(dsin(pi*j/n1),dcos(pi*j/n2))
            enddo
         enddo
      enddo
c
c     -----------------------
c     start tests
c     -----------------------
c
      iflag = 1
      print*,'Starting 3D testing: ', 'nj =',nj, 'ms,mt,mu =',ms,mt,mu

         t1=second()        
c$         t1=omp_get_wtime()
         call dirft3d1(nj,xj,yj,zj,cj,iflag,ms,mt,mu,fk0)
         t2=second()        
c$         t2=omp_get_wtime()
         write(*,*) 'time, direct=*',t2-t1

         t1=second()        
c$         t1=omp_get_wtime()
         call dirft3d2(nj,xj,yj,zj,cj0,iflag,ms,mt,mu,fk0)
         t2=second()        
c$         t2=omp_get_wtime()
         write(*,*) 'time, direct=*',t2-t1

      do i = 1,4

         if (i.eq.1) eps=1d-4
         if (i.eq.2) eps=1d-8
         if (i.eq.3) eps=1d-12
         if (i.eq.4) eps=1d-16
c extended/quad precision tests
         if (i.eq.5) eps=1d-20
         if (i.eq.6) eps=1d-24
         if (i.eq.7) eps=1d-28
         if (i.eq.8) eps=1d-32
	 print*,' '
	 print*,' Requested precision eps =',eps
	 print*,' '
c
c     -----------------------
c     call 3D Type 1 method
c     -----------------------
c

         t1=second()
c$         t1=omp_get_wtime()
         call nufft3dkbi(nj,xj,yj,zj,eps,ms,mt,mu,ier,w,lw,lused)
         t2=second()
c$         t2=omp_get_wtime()
         write(*,*) 'init=*',t2-t1

         t1=second()        
c$         t1=omp_get_wtime()
         call nufft3d1f90(nj,xj,yj,zj,cj,iflag,eps,ms,mt,mu,fk1,ier)
         t2=second()        
c$         t2=omp_get_wtime()
         write(*,*) 'time, gs=*',t2-t1
         print *, ' ier = ',ier
         call errcomp(fk0,fk1,ms*mt*mu,err)
         print *, ' type 1 err = ',err

         t1=second()        
c$         t1=omp_get_wtime()
      call nufft3d1f90kbw(nj,xj,yj,zj,cj,iflag,eps,ms,mt,mu,fk1,ier,w)
         t2=second()        
c$         t2=omp_get_wtime()
         write(*,*) 'time, kb=*',t2-t1
         print *, ' ier = ',ier
         call errcomp(fk0,fk1,ms*mt*mu,err)
         print *, ' type 1 err = ',err
c       
c     -----------------------
c      call 3D Type 2 method
c     -----------------------

         t1=second()        
c$         t1=omp_get_wtime()
         call nufft3d2f90(nj,xj,yj,zj,cj1,iflag,eps,ms,mt,mu,fk0,ier)
         t2=second()        
c$         t2=omp_get_wtime()
         write(*,*) 'time, gs=*',t2-t1
         print *, ' ier = ',ier
         call errcomp(cj0,cj1,nj,err)
         print *, ' type 2 err = ',err
c
         t1=second()        
c$         t1=omp_get_wtime()
      call nufft3d2f90kbw(nj,xj,yj,zj,cj1,iflag,eps,ms,mt,mu,fk0,ier,w)
         t2=second()        
c$         t2=omp_get_wtime()
         write(*,*) 'time, kb=*',t2-t1
         print *, ' ier = ',ier
         call errcomp(cj0,cj1,nj,err)
         print *, ' type 2 err = ',err
c
         cycle
c     -----------------------
c      call 3D Type3 method
c     -----------------------
         nk = ms*mt*mu
         do k1 = 1, nk
            sk(k1) = 12*(dcos(k1*pi/nk))
            tk(k1) = 8*(dsin(-pi/2+k1*pi/nk))
            uk(k1) = 10*(dcos(k1*pi/nk))
         enddo

         call dirft3d3(nj,xj,yj,zj,cj,iflag,nk,sk,tk,uk,fk0)

         t1=second()        
c$         t1=omp_get_wtime()
         call nufft3d3f90(nj,xj,yj,zj,cj,iflag,eps,nk,sk,tk,uk,fk1,ier)
         t2=second()        
c$         t2=omp_get_wtime()
         write(*,*) 'time, gs=*',t2-t1
         print *, ' ier = ',ier
         call errcomp(fk0,fk1,nk,err)
         print *, ' type 3 err = ',err
      enddo 
      stop
      end
c
c
c
c
c
      subroutine errcomp(fk0,fk1,n,err)
      implicit none
      integer k,n
      complex*16 fk0(n), fk1(n)
      real *8 salg,ealg,err
c
      ealg = 0d0
      salg = 0d0
      do k = 1, n
         ealg = ealg + cdabs(fk1(k)-fk0(k))**2
         salg = salg + cdabs(fk0(k))**2
      enddo
      err =sqrt(ealg/salg)
      return
      end
