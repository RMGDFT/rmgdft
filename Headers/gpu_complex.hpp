#pragma once

#include <cmath>
#include <complex>
#include <type_traits>

// Portable host/device macro
#if defined(__CUDACC__) || defined(__HIPCC__)
  #define GPU_HD __host__ __device__
#else
  #define GPU_HD
#endif

template <typename T>
struct alignas(2 * sizeof(T)) Complex {
    T re;
    T im;

    // Default constructor preserves trivial default construction
    Complex() = default;

    GPU_HD constexpr Complex(T r, T i = T(0))
        : re(r), im(i) {}

    // Cross-precision conversion from another Complex<U>
    template <typename U>
    GPU_HD constexpr Complex(const Complex<U>& c)
        : re(static_cast<T>(c.re)),
          im(static_cast<T>(c.im)) {}

    // Conversion from std::complex<U> (host only)
    template <typename U>
    Complex(const std::complex<U>& c)
        : re(static_cast<T>(c.real())),
          im(static_cast<T>(c.imag())) {}

    // Conversion to std::complex<T> (host only)
    operator std::complex<T>() const {
        return std::complex<T>(re, im);
    }

    GPU_HD constexpr T real() const { return re; }
    GPU_HD constexpr T imag() const { return im; }

    // Compound assignment operators (Complex)
    GPU_HD constexpr Complex& operator+=(const Complex& o) {
        re += o.re;
        im += o.im;
        return *this;
    }

    GPU_HD constexpr Complex& operator-=(const Complex& o) {
        re -= o.re;
        im -= o.im;
        return *this;
    }

    GPU_HD constexpr Complex& operator*=(const Complex& o) {
        T r = re * o.re - im * o.im;
        im = re * o.im + im * o.re;
        re = r;
        return *this;
    }

    GPU_HD constexpr Complex& operator/=(const Complex& o) {
        using std::fabs;
        // Smith's algorithm avoids overflow/underflow
        if (fabs(o.re) >= fabs(o.im)) {
            T r = o.im / o.re;
            T d = o.re + r * o.im;

            T tmp = (re + im * r) / d;
            im = (im - re * r) / d;
            re = tmp;
        } else {
            T r = o.re / o.im;
            T d = o.im + r * o.re;

            T tmp = (re * r + im) / d;
            im = (im * r - re) / d;
            re = tmp;
        }
        return *this;
    }

    // Compound assignment operators (Scalar)
    GPU_HD constexpr Complex& operator+=(T s) {
        re += s;
        return *this;
    }

    GPU_HD constexpr Complex& operator-=(T s) {
        re -= s;
        return *this;
    }

    GPU_HD constexpr Complex& operator*=(T s) {
        re *= s;
        im *= s;
        return *this;
    }

    GPU_HD constexpr Complex& operator/=(T s) {
        re /= s;
        im /= s;
        return *this;
    }
};

// Unary operators
template <typename T>
GPU_HD constexpr Complex<T> operator+(const Complex<T>& a) {
    return a;
}

template <typename T>
GPU_HD constexpr Complex<T> operator-(const Complex<T>& a) {
    return {-a.re, -a.im};
}

// Binary arithmetic operators (Complex + Complex)
template <typename T>
GPU_HD constexpr Complex<T> operator+(Complex<T> a, const Complex<T>& b) {
    return a += b;
}

template <typename T>
GPU_HD constexpr Complex<T> operator-(Complex<T> a, const Complex<T>& b) {
    return a -= b;
}

template <typename T>
GPU_HD constexpr Complex<T> operator*(Complex<T> a, const Complex<T>& b) {
    return a *= b;
}

template <typename T>
GPU_HD constexpr Complex<T> operator/(Complex<T> a, const Complex<T>& b) {
    return a /= b;
}

// Binary arithmetic operators (Complex + Scalar, allowing mixed arithmetic types like double * float)
template <typename T, typename U, typename = typename std::enable_if<std::is_arithmetic<U>::value>::type>
GPU_HD constexpr Complex<T> operator+(Complex<T> a, U s) {
    return a += static_cast<T>(s);
}

template <typename T, typename U, typename = typename std::enable_if<std::is_arithmetic<U>::value>::type>
GPU_HD constexpr Complex<T> operator+(U s, Complex<T> a) {
    return a += static_cast<T>(s);
}

template <typename T, typename U, typename = typename std::enable_if<std::is_arithmetic<U>::value>::type>
GPU_HD constexpr Complex<T> operator-(Complex<T> a, U s) {
    return a -= static_cast<T>(s);
}

template <typename T, typename U, typename = typename std::enable_if<std::is_arithmetic<U>::value>::type>
GPU_HD constexpr Complex<T> operator-(U s, const Complex<T>& a) {
    return {static_cast<T>(s) - a.re, -a.im};
}

template <typename T, typename U, typename = typename std::enable_if<std::is_arithmetic<U>::value>::type>
GPU_HD constexpr Complex<T> operator*(Complex<T> a, U s) {
    return a *= static_cast<T>(s);
}

template <typename T, typename U, typename = typename std::enable_if<std::is_arithmetic<U>::value>::type>
GPU_HD constexpr Complex<T> operator*(U s, Complex<T> a) {
    return a *= static_cast<T>(s);
}

template <typename T, typename U, typename = typename std::enable_if<std::is_arithmetic<U>::value>::type>
GPU_HD constexpr Complex<T> operator/(Complex<T> a, U s) {
    return a /= static_cast<T>(s);
}

template <typename T, typename U, typename = typename std::enable_if<std::is_arithmetic<U>::value>::type>
GPU_HD constexpr Complex<T> operator/(U s, const Complex<T>& a) {
    return Complex<T>(static_cast<T>(s), T(0)) /= a;
}

// Common math functions
template <typename T>
GPU_HD inline Complex<T> conj(const Complex<T>& z) {
    return {z.re, -z.im};
}

template <typename T>
GPU_HD constexpr T norm(const Complex<T>& z) {
    return z.re * z.re + z.im * z.im;
}

template <typename T>
GPU_HD inline T abs(const Complex<T>& z) {
    using std::hypot;
    return hypot(z.re, z.im);
}

template <typename T>
GPU_HD inline Complex<T> exp(const Complex<T>& z) {
    using std::cos;
    using std::exp;
    using std::sin;
    T e = exp(z.re);
    return {e * cos(z.im), e * sin(z.im)};
}

template <typename T>
GPU_HD inline Complex<T> sqrt(const Complex<T>& z) {
    using std::fabs;
    using std::hypot;
    using std::sqrt;
    if (z.re == T(0) && z.im == T(0)) {
        return {T(0), T(0)};
    }
    T r = hypot(z.re, z.im);
    if (z.re >= T(0)) {
        T t = sqrt(T(0.5) * (r + z.re));
        return {t, T(0.5) * z.im / t};
    } else {
        T t = sqrt(T(0.5) * (r - z.re));
        return {T(0.5) * fabs(z.im) / t, z.im >= T(0) ? t : -t};
    }
}

