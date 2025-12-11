module potential
   use iso_c_binding
   implicit none
   real(c_double) :: k1 = 0.1, k2 = 0.25, eps = 0.1, sigma = 4.0, pw = 10.0d0
   real(c_double), parameter :: pi = 3.141592653589793

contains

   function funcp(r, RR) result(r_result)
      implicit none
      real(c_double) :: r, RR, r_result
      r_result = eps*(fcp2(r, k1, RR) - 2*fcp2(r, k2, RR) + (sigma/(r - (RR - sigma/4)))&
                     &**10)
   end function funcp

   function fcp2(y, z, RR) result(r_result)
      implicit none
      real(c_double) :: y, x, RR, z, R, r_result, vcl
      real(c_double) :: xx, gx, dgx
      R = RR/sigma
      vcl = 4*pi*R**3
      xx = y/sigma
      x = R*z
      gx = (x*cosh(x) - sinh(x))/x**3
      dgx = -3*gx/x + sinh(x)/x**2
      r_result = vcl*(-dgx*(R/xx) + gx)*exp(-z*xx)
   end function fcp2

   function fcp(y, z, RR) result(r_result)
      implicit none
      real(c_double) :: y, x, RR, z, R, r_result
      R = RR/sigma
      x = y/sigma
      r_result = (2*pi*(2*R*z*(3 + x*z)*cosh(R*z) - 2*(3 + x*z + R**2*z**2)&
                       &*sinh(R*z)))/(exp(x*z)*x*z**4)
   end function fcp

   function funcl2(r, RR, RR1) result(r_result)
      implicit none
      real(c_double) :: r, RR, RR1, r_result
      r_result = eps*(fcl(r, k1, RR, RR1) - 2*fcl(r, k2, RR, RR1) + (sigma/(r - (RR + RR1&
           &- sigma/2)))&
           &**10)
   end function funcl2

   function fcl(y, z, RR, RR1) result(r_result)
      implicit none
      real(c_double) :: y, x, RR, RR1, z, R, R1, r_result, vcl, vcl1
      real(c_double) :: xx, x1, gx, gx1, dgx, dgx1
      R = RR/sigma
      vcl = 4*pi*R**3
      R1 = RR1/sigma
      vcl1 = 4*pi*R1**3
      xx = y/sigma
      x = R*z
      x1 = R1*z
      gx = (x*cosh(x) - sinh(x))/x**3
      dgx = -3*gx/x + sinh(x)/x**2
      gx1 = (x1*cosh(x1) - sinh(x1))/x1**3
      dgx1 = -3*gx1/x1 + sinh(x1)/x1**2
      r_result = vcl*vcl1*(-dgx*gx1*(R/xx) - gx*dgx1*(R1/xx) + gx*gx1)*exp(-z*xx)
   end function fcl

   function fpotint(x, uint, ru, n) result(r_result)
      implicit none
      integer :: n, index
      real(c_double) :: x, dr
      real(c_double) :: uint(n), ru(n), r_result
      dr = ru(2) - ru(1)
      index = int((x - ru(1))/dr) + 1
      if (index < 1) then
         r_result = 1
      else if (index >= n) then
         r_result = 0
      else
         r_result = uint(index) + (x - ru(index))*(uint(index + 1) - uint(index))/dr
      end if
   end function fpotint

   function fpot(x, Rc, ucut) result(r_result)
      implicit none
      real(c_double), intent(in) :: x, Rc, ucut
      real(c_double) :: r_result
      if (x < Rc/sigma) then
         r_result = eps*(exp(-k1*x) - 2*exp(-k2*x) + 1.0/(x**pw)) - ucut
      else
         r_result = 0
      end if
   end function fpot

   subroutine intpot(r, r2c, uint, uint2, Rc, RR, RR1, params, n)
      implicit none
      integer, intent(in) :: n
      real(c_double), intent(in) :: r(n), r2c(n), Rc, RR, RR1, params(5)
      real(c_double), intent(out) :: uint(n), uint2(n)
      integer :: ndeg = 30, nr = 200
      real(c_double), allocatable, dimension(:) :: xroot, w
      real(c_double) ::  rx, dr, suma, sumau, s, r1, ucut, x
      integer :: i, j, k
      k1 = params(1)
      k2 = params(2)
      eps = params(3)
      sigma = params(4)
      pw = params(5)
      allocate (xroot(ndeg), w(ndeg))
      call gauleg(-1.0d0, 1.0d0, xroot, w, ndeg)
      x = Rc/sigma
      ucut = eps*(exp(-k1*x) - 2*exp(-k2*x))
      dr = RR/nr
      do i = 1, n
         rx = r(i)
         suma = 0
         do j = 0, nr
            s = j*dr
            sumau = 0
            do k = 1, ndeg
               r1 = sqrt(rx**2 + s**2 - 2*rx*s*xroot(k))/sigma
               sumau = sumau + w(k)*fpot(r1, Rc, ucut)
            end do
            suma = suma + sumau*s**2
         end do
         uint(i) = 2*pi*suma*dr
      end do
      !
      ! Two sphere interaction
      !
      dr = RR1/nr
      do i = 1, n
         rx = r2c(i)
         suma = 0
         do j = 0, nr
            s = j*dr
            sumau = 0
            do k = 1, ndeg
               r1 = sqrt(rx**2 + s**2 - 2*rx*s*xroot(k))
               sumau = sumau + w(k)*fpotint(r1, uint, r, n)
            end do
            suma = suma + sumau*s**2
         end do
         uint2(i) = 2*pi*suma*dr
      end do
   end subroutine intpot

   subroutine gauleg(x1, x2, x, w, n)
      implicit none

      real(c_double)::  p1, p2, p3, pp, xi, xj, xl, xm, xn, z, z1
      integer i, j, m, n
      real(c_double) :: x1, x2, x(n), w(n)
      real(c_double), parameter :: epsi = 3.0D-14
      !
      !     Legendre weights normalized to 1
      !
      m = (n + 1)/2
      xn = dble(n)
      xm = 0.5*(x2 + x1)
      xl = 0.5*(x2 - x1)
      do i = 1, m
         xi = dble(i)
         z = cos(pi*(xi - .25D0)/(xn + .5D0))
         do while (.TRUE.)
            p1 = 1.0D0
            p2 = 0.0D0
            do j = 1, n
               xj = dble(j)
               p3 = p2
               p2 = p1
               p1 = ((2.0D0*xj - 1.0D0)*z*p2 - (xj - 1.0D0)*p3)/xj
            end do
            pp = xn*(z*p1 - p2)/(z*z - 1.0D0)
            z1 = z
            z = z1 - p1/pp
            if (dabs(z - z1) .LE. epsi) then
               x(i) = xm - xl*z
               x(n + 1 - i) = xm + xl*z
               !
               !     Legendre weights normalized to 1
               !
               w(i) = 2.0*xl/((1.0D0 - z*z)*pp*pp)
               w(n + 1 - i) = w(i)
               goto 100
            end if
         end do
100   end do
      !
   end subroutine gauleg

end module potential

subroutine write_pot(RR, dens) bind(C, name="write_pot")
   use iso_c_binding
   use potential
   implicit none
   real(c_double), intent(in), value :: RR
   real(c_double), intent(in), value :: dens
   real(c_double) :: dr = 0.5, rmin = 15.0, rmin2 = 22.0, Rc = 60.0, RR1, &
       & ucut, x, dens1, params(5), Rci, rmini
   real(c_double), allocatable :: r(:), r2c(:), uint(:), uint2(:), udev(:)
   character(len=8) :: date, time
   integer :: n, i

   params(1) = 0.1 ! k1
   params(2) = 0.25 ! k2
   params(3) = 0.1 ! eps
   params(4) = 4.0 ! sigma
   params(5) = 10.0d0
   RR1 = RR
   dens1 = dens
   n = 20000
   Rci = 1.55*Rc
   rmin2 = 0.96875*(2*RR)
   dr = (Rci - rmin2)/(n - 1)
   allocate (r(n), r2c(n), uint(n), uint2(n), udev(n))
   do i = 1, n
      r(i) = rmin + (i - 1)*dr
      r2c(i) = rmin2 + (i - 1)*dr
   end do
   call intpot(r, r2c, uint, uint2, Rc, RR, RR1, params, n)
   call date_and_time(date, time)
   open (88, file="pot.dat")
   write (88, "('# Potential file created on ',a8,' at ',a8)") date, time
   write (88, "('# integrated Potential with k1,k2,eps, sigma, pw =', 5f10.5//'SARLI')") params(1:5)
   write (88, "('N ',i7,' R ', 2f15.7/)") n, rmin2, Rci
   do i = 2, n - 1
      udev(i) = (uint2(i + 1) - uint2(i - 1))/(2*dr)
   end do
   udev(1) = 2*udev(2) - udev(3)
   udev(n) = 0
   do i = 1, n
      write (88, '(i10,3f20.12)') i, r2c(i), dens*dens1*uint2(i), -dens*dens1*udev(i)
   end do
   close(88)
end subroutine write_pot
