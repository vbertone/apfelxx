!-- GPLs G(a1,...,an; y) of a single argument y with constant real letters, for the GPLs of z alone (computed once
!-- per z). At |y| <= 0.1 a power series in y with log(y) terms; otherwise the value is continued along a path from
!-- there by Taylor series, using dG(a,w;y)/dy = G(w;y)/(y - a), each step at most 0.3 of the distance to the nearest
!-- singular point (0 or a letter). For real y > 1 the path passes above y = 1, which gives the value at y + i0.
module mod_zgpl
  use mod_types
  implicit none
  private
  public :: zgpl
  integer, parameter :: NS = 30, MAXW = 4
  real(dp), parameter :: ystart = 0.1_dp, stepfrac = 0.3_dp
  real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
contains

  !-- G(w; y); a word with a letter 1 and real y > 1 is evaluated at y + i0
  complex(dp) function zgpl(w, y) result(res)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: y
    integer :: n
    complex(dp) :: f(MAXW), y0, dir
    real(dp) :: r, yr
    n = size(w)
    if (all(w == 0.0_dp)) then   !-- log(y)^n/n! (tiny near y = 1, where the continuation is only absolutely accurate)
       res = log(y)**n/gamma(real(n + 1, dp))
       return
    endif
    if (abs(y) <= ystart) then
       call series0(w, y, f)
       res = f(1)
       return
    endif
    dir = y/abs(y)
    y0 = ystart*dir
    call series0(w, y0, f)
    yr = real(y, dp)
    if (aimag(y) == 0.0_dp .and. yr > 1.0_dp .and. any(w == 1.0_dp)) then
       !-- real axis to 1 - r, half circle above y = 1, real axis to y
       r = 0.5_dp*min(1.0_dp, yr - 1.0_dp)
       call segment(w, y0, cmplx(1.0_dp - r, 0.0_dp, dp), f)
       call arc(w, r, f)
       call segment(w, cmplx(1.0_dp + r, 0.0_dp, dp), y, f)
    else
       call segment(w, y0, y, f)
    endif
    res = f(1)
  end function zgpl

  !-- distance from p to the nearest singular point (0 and the letters)
  real(dp) function sdist(w, p)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: p
    integer :: k
    sdist = abs(p)
    do k = 1, size(w)
       if (w(k) /= 0.0_dp) sdist = min(sdist, abs(p - w(k)))
    enddo
  end function sdist

  !-- continue f = (G(w(k:n); p), k = 1..n) from p to q along the straight line
  subroutine segment(w, p0, q, f)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: p0, q
    complex(dp), intent(inout) :: f(:)
    complex(dp) :: p, h
    real(dp) :: hmax
    p = p0
    do
       hmax = stepfrac*sdist(w, p)
       if (abs(q - p) <= hmax) then
          call taylor(w, p, q - p, f)
          return
       endif
       h = hmax*(q - p)/abs(q - p)
       call taylor(w, p, h, f)
       p = p + h
    enddo
  end subroutine segment

  !-- continue f from 1 - r to 1 + r along the half circle |y - 1| = r in the upper half plane
  subroutine arc(w, r, f)
    real(dp), intent(in) :: w(:), r
    complex(dp), intent(inout) :: f(:)
    integer :: k, nstep
    complex(dp) :: p, q
    nstep = 16   !-- chord 2 r sin(pi/32) < 0.3 r (the distance to y = 1 on the circle)
    p = cmplx(1.0_dp - r, 0.0_dp, dp)
    do k = 1, nstep
       q = 1.0_dp + r*exp(cmplx(0.0_dp, pi*(1.0_dp - real(k, dp)/nstep), dp))
       if (k == nstep) q = cmplx(1.0_dp + r, 0.0_dp, dp)
       call taylor(w, p, q - p, f)
       p = q
    enddo
  end subroutine arc

  !-- one Taylor step: f(p) -> f(p + h); c_k(m+1) = inv S(m)/(m+1), S(m) = sum_j c_(k+1)(m-j) (-inv)^j = c_(k+1)(m) - inv S(m-1),
  !-- inv = 1/(p - a_k) (the series of 1/(y - a_k) at p is geometric)
  subroutine taylor(w, p, h, f)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: p, h
    complex(dp), intent(inout) :: f(:)
    complex(dp) :: c(0:NS, MAXW+1), inv, sm
    integer :: n, k, m
    n = size(w)
    c = 0.0_dp
    c(0, n+1) = 1.0_dp
    do k = n, 1, -1
       c(0, k) = f(k)
       inv = 1.0_dp/(p - w(k))
       sm = 0.0_dp
       do m = 0, NS-1
          sm = c(m, k+1) - inv*sm
          c(m+1, k) = inv*sm/real(m+1, dp)
       enddo
    enddo
    do k = 1, n
       f(k) = c(NS, k)
       do m = NS-1, 0, -1
          f(k) = f(k)*h + c(m, k)
       enddo
    enddo
  end subroutine taylor

  !-- f(k) = G(w(k:n); y) for small |y|: sum_{m,j} e(m,j) y^m log(y)^j (log on the principal branch), built from
  !-- G(a, v; y) = int_0^y dt/(t - a) G(v; t) (as in mod_hpl); trailing zeros give the powers of log(y)
  subroutine series0(w, y, f)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: y
    complex(dp), intent(out) :: f(:)
    real(dp) :: e(0:NS, 0:MAXW), g(0:NS, 0:MAXW), a, fact
    complex(dp) :: lg, yp, s, pl
    integer :: n, k, m, j, i
    n = size(w)
    lg = log(y)
    e = 0.0_dp
    e(0, 0) = 1.0_dp
    do k = n, 1, -1
       a = w(k)
       if (a /= 0.0_dp) then
          g(0, :) = -e(0, :)/a
          do m = 1, NS
             g(m, :) = (g(m-1, :) - e(m, :))/a
          enddo
          e = integ(g)
       else if (any(e(0, :) /= 0.0_dp)) then   !-- all-zero tail: log(y)^p/p!
          g = e
          e = 0.0_dp
          do j = 0, MAXW-1
             e(0, j+1) = g(0, j)/real(j+1, dp)
          enddo
       else
          g = 0.0_dp
          g(0:NS-1, :) = e(1:NS, :)
          e = integ(g)
       endif
       s = 0.0_dp
       yp = 1.0_dp
       do m = 0, NS
          pl = e(m, MAXW)
          do j = MAXW-1, 0, -1
             pl = pl*lg + e(m, j)
          enddo
          s = s + yp*pl
          yp = yp*y
       enddo
       f(k) = s
    enddo
  contains
    !-- int_0^t s^m log(s)^j ds = t^(m+1) sum_i (-1)^i j!/(j-i)! log(t)^(j-i)/(m+1)^(i+1)
    function integ(gg) result(c)
      real(dp), intent(in) :: gg(0:NS, 0:MAXW)
      real(dp) :: c(0:NS, 0:MAXW)
      c = 0.0_dp
      do m = 0, NS-1
         do j = 0, MAXW
            if (gg(m, j) == 0.0_dp) cycle
            fact = 1.0_dp
            do i = 0, j
               c(m+1, j-i) = c(m+1, j-i) + gg(m, j)*fact/real(m+1, dp)**(i+1)
               fact = -fact*real(j-i, dp)
            enddo
         enddo
      enddo
    end function integ
  end subroutine series0

end module mod_zgpl
