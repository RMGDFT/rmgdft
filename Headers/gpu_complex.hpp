
#pragma once

#include <cmath>
#include <complex>

// Portable host/device macro
#if defined(__CUDACC__) || defined(__HIPCC__)
  #define GPU_HD __host__ __device__
#else
  #define GPU_HD
#endif

template <typename T>
struct Complex {
    T re;
    T im;

    // Constructors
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

    // Compound assignment operators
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

    GPU_HD constexpr Complex& operator/=(const Complex& o) {
        // Smith's algorithm avoids overflow/underflow
        // for large/small exponents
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
};

// Binary arithmetic operators
template <typename T>
GPU_HD constexpr Complex<T> operator+(
    Complex<T> a, const Complex<T>& b) {
    return a += b;
}

template <typename T>
GPU_HD constexpr Complex<T> operator-(
    Complex<T> a, const Complex<T>& b) {
    return a -= b;
}

template <typename T>
GPU_HD constexpr Complex<T> operator*(
    Complex<T> a, const Complex<T>& b) {
    return a *= b;
}

template <typename T>
GPU_HD constexpr Complex<T> operator/(
    Complex<T> a, const Complex<T>& b) {
    return a /= b;
}

template <typename T>
GPU_HD constexpr Complex<T> operator*(Complex<T> a, T s) {
    return a *= s;
}

template <typename T>
GPU_HD constexpr Complex<T> operator*(T s, Complex<T> a) {
    return a *= s;
}

template <typename T>
GPU_HD constexpr Complex<T> operator-(
    const Complex<T>& a) {
    return {-a.re, -a.im};
}

// Common math functions
// Uses unqualified calls so nvcc/hipcc resolve device math intrinsics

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
    return hypot(z.re, z.im);
}

template <typename T>
GPU_HD inline Complex<T> exp(const Complex<T>& z) {
    T e = exp(z.re);
    return {e * cos(z.im), e * sin(z.im)};
}

