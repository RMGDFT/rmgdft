/*
 *
 * Copyright 2027 The RMG Project Developers. See the COPYRIGHT file 
 * at the top-level directory of this distribution or in the current
 * directory.
 * 
 * This file is part of RMG. 
 * RMG is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 2 of the License, or
 * any later version.
 *
 * RMG is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
*/

#include <algorithm>
#include <cctype>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <boost/math/special_functions/bessel.hpp>

#include "GaussianECP.h"
#include "blas.h"

static const double pi = 3.14159265358979323846;

// Kinetic energy (Ha) above which the accuracy required of the projectors is reduced
static const double ecp_t0 = 5.0;

// Dawson integral from Rybicki's method with a series for small x
static double dawson(double x)
{
    if(std::abs(x) < 0.5)
    {
        double t = x, sum = x;
        for(int k = 1;k < 25;k++)
        {
            t *= -2.0 * x * x / (double)(2*k + 1);
            sum += t;
        }
        return sum;
    }
    const double h = 0.2;
    const double ax = std::abs(x);
    const int n0 = 2 * (int)std::lround(0.5 * ax / h);
    const double xp = ax - n0 * h;
    double sum = 0.0;
    for(int m = 1;m <= 41;m += 2)
    {
        sum += std::exp(-(xp - m*h)*(xp - m*h)) / (double)(n0 + m);
        sum += std::exp(-(xp + m*h)*(xp + m*h)) / (double)(n0 - m);
    }
    return std::copysign(sum / std::sqrt(pi), x);
}

// Modified spherical bessel function of the first kind i_l(z) multiplied by exp(-z)
static double sph_bessel_i_scaled(int l, double z)
{
    if(z < 5.0)
    {
        double pre = 1.0;
        for(int k = 1;k <= l;k++) pre *= z / (double)(2*k + 1);
        double t = 1.0, sum = 1.0;
        for(int k = 1;k < 60;k++)
        {
            t *= 0.5 * z * z / (k * (2.0*(l + k) + 1.0));
            sum += t;
            if(t < 1.0e-17*sum) break;
        }
        return std::exp(-z) * pre * sum;
    }
    const double e = std::exp(-2.0*z);
    double a = (1.0 - e) / (2.0*z);
    if(l == 0) return a;
    double b = (1.0 + e) / (2.0*z) - a / z;
    for(int k = 1;k < l;k++)
    {
        double c = a - (2*k + 1) / z * b;
        a = b;
        b = c;
    }
    return b;
}

double EcpRadial(const EcpTerms &t, double r)
{
    double sum = 0.0;
    for(auto &k : t) sum += k.c * std::pow(r, k.n - 2) * std::exp(-k.a * r * r);
    return sum;
}

double EcpKernel(const EcpTerms &t, int l, double G, double K, int dl)
{
    double sum = 0.0;
    for(auto &k : t)
    {
        const double a = k.a;
        const double z = G*K / (2.0*a);
        const double A = (G*G + K*K) / (4.0*a);
        const double e = k.c * std::sqrt(pi) * std::exp(-(G - K)*(G - K) / (4.0*a));
        const double il = sph_bessel_i_scaled(l, z);
        const double ip = sph_bessel_i_scaled(l + 1, z);
        const double zdil = z*ip + l*il;    // z * i_l'(z)

        // Each case has the form pre * a^(-pw) * exp(-A) * f(z) for n=2
        double f, zdf, pw, pre;
        if(dl == 0)
        {
            f = il;
            zdf = zdil;
            pw = 1.5;
            pre = 0.25;
        }
        else if(dl > 0)
        {
            f = G*il - K*ip;
            zdf = G*zdil - K*(z*il - (l + 2)*ip);
            pw = 2.5;
            pre = 0.125;
        }
        else
        {
            const double im = sph_bessel_i_scaled(l - 1, z);
            f = K*im - G*il;
            zdf = K*(z*il + (l - 1)*im) - G*zdil;
            pw = 2.5;
            pre = 0.125;
        }
        if(k.n == 2)
        {
            sum += e * pre * std::pow(a, -pw) * f;
        }
        else
        {
            // n=4 follows from applying -d/da to the n=2 result. Parse() rejects anything else.
            sum += e * pre * std::pow(a, -pw - 1.0) * ((pw - A)*f + zdf);
        }
    }
    return sum;
}

void EcpChannel::Build(double gmax, double tol)
{
    // The kernel is smooth on a scale set by its range in real space so the number of
    // quadrature points has to increase with gmax and for more extended potentials.
    double amin = terms[0].a;
    for(auto &k : terms) amin = std::min(amin, k.a);
    int nq = 48 + (int)(2.5 * gmax / std::sqrt(amin));
    nq = std::min(nq, 400);

    std::vector<double> s(nq), ev(nq), M((size_t)nq * nq);
    node.resize(nq);
    for(int i = 0;i < nq;i++)
    {
        // Gauss-Legendre points and weights
        double y = std::cos(pi * (i + 0.75) / (nq + 0.5)), dp = 0.0;
        for(int it = 0;it < 50;it++)
        {
            double p0 = 1.0, p1 = y;
            for(int k = 2;k <= nq;k++)
            {
                double p2 = ((2*k - 1)*y*p1 - (k - 1)*p0) / (double)k;
                p0 = p1;
                p1 = p2;
            }
            dp = nq * (y*p1 - p0) / (y*y - 1.0);
            double d = p1 / dp;
            y -= d;
            if(std::abs(d) < 1.0e-15) break;
        }
        node[i] = 0.5 * gmax * (y + 1.0);
        double wt = gmax / ((1.0 - y*y)*dp*dp);
        // Wavefunctions have very little weight at G-vectors close to the cutoff so there is no need
        // for the projectors to be accurate there. The error is weighted to take this into account.
        s[i] = std::sqrt(2.0 * wt / pi) * node[i] * std::pow(1.0 + 0.5*node[i]*node[i]/ecp_t0, -1.5);
    }
    for(int i = 0;i < nq;i++)
        for(int k = 0;k < nq;k++) M[i*(size_t)nq + k] = s[i] * s[k] * EcpKernel(terms, l, node[i], node[k]);

    int lwork = 32*nq, info;
    std::vector<double> work(lwork);
    char jobz = 'V', uplo = 'U';
    dsyev(&jobz, &uplo, &nq, M.data(), &nq, ev.data(), work.data(), &lwork, &info);
    if(info) throw std::runtime_error("diagonalization of gaussian ecp kernel failed");

    std::vector<int> order(nq);
    for(int i = 0;i < nq;i++) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int i, int k) { return std::abs(ev[i]) > std::abs(ev[k]); });

    D.clear();
    w.clear();
    for(int q : order)
    {
        if(std::abs(ev[q]) < tol) break;
        D.push_back(ev[q]);
        for(int i = 0;i < nq;i++) w.push_back(s[i] * M[q*(size_t)nq + i] / ev[q]);
    }
}

void EcpChannel::BetaG(double G, int dl, double *f) const
{
    const int nq = node.size();
    for(int n = 0;n < size();n++) f[n] = 0.0;
    for(int i = 0;i < nq;i++)
    {
        double t1 = 4.0 * pi * EcpKernel(terms, l, G, node[i], dl);
        for(int n = 0;n < size();n++) f[n] += t1 * w[n*nq + i];
    }
}

void EcpChannel::BetaR(double r, double *f) const
{
    const int nq = node.size();
    for(int n = 0;n < size();n++) f[n] = 0.0;
    double v = EcpRadial(terms, r);
    if(std::abs(v) < 1.0e-14) return;
    for(int i = 0;i < nq;i++)
    {
        double t1 = v * boost::math::sph_bessel(l, node[i]*r);
        for(int n = 0;n < size();n++) f[n] += t1 * w[n*nq + i];
    }
}

void GaussianECP::Parse(const std::string &contents)
{
    const std::string lvals = "spdfg";
    std::istringstream ss(contents);
    std::string line;
    bool in_so = false;
    EcpTerms *cur = NULL;

    while(std::getline(ss, line))
    {
        line = line.substr(0, line.find('#'));
        std::istringstream ls(line);
        std::vector<std::string> f;
        std::string s;
        while(ls >> s)
        {
            for(auto &c : s) c = std::tolower((unsigned char)c);
            f.push_back(s);
        }
        if(f.empty() || f[0] == "ecp" || f[0] == "end") continue;
        if(f[0] == "so")
        {
            in_so = true;
            cur = NULL;
            continue;
        }
        try
        {
            if(f.size() == 3 && f[1] == "nelec")
            {
                symbol = f[0];
                symbol[0] = std::toupper((unsigned char)symbol[0]);
                ncore = std::stoi(f[2]);
                continue;
            }
            if(f.size() == 2)
            {
                std::string::size_type l = (f[1].size() == 1) ? lvals.find(f[1]) : std::string::npos;
                if(f[1] == "ul" && !in_so) cur = &local;
                else if(l != std::string::npos) cur = in_so ? &spinorbit[(int)l] : &nonlocal[(int)l];
                else throw std::runtime_error("");
                continue;
            }
            if(f.size() != 3 || !cur) throw std::runtime_error("");
            // Fortran style exponents
            for(int i = 1;i < 3;i++) std::replace(f[i].begin(), f[i].end(), 'd', 'e');
            EcpTerm t = {std::stoi(f[0]), std::stod(f[1]), std::stod(f[2])};
            bool valid = (cur == &local) ? (t.n >= 1 && t.n <= 4) : (t.n == 2 || t.n == 4);
            if(!valid || t.a <= 0.0) throw std::runtime_error("");
            if(t.c != 0.0) cur->push_back(t);
        }
        catch(const std::exception &e)
        {
            throw std::runtime_error("unable to parse or unsupported term in gaussian ecp line: " + line);
        }
    }

    // Some elements (e.g. H) have placeholder channels with all coefficients zero
    for(auto it = nonlocal.begin();it != nonlocal.end();) it = it->second.empty() ? nonlocal.erase(it) : std::next(it);
    for(auto it = spinorbit.begin();it != spinorbit.end();) it = it->second.empty() ? spinorbit.erase(it) : std::next(it);

    Z = 0.0;
    for(auto &k : local) if(k.n == 1) Z += k.c;
    if(Z <= 0.0) throw std::runtime_error("no local potential or valence charge found in gaussian ecp file");
}

double GaussianECP::VlocR(double r) const
{
    // -Z/r is combined with the n=1 terms to avoid cancellation errors at small r
    double v = 0.0;
    for(auto &k : local)
    {
        if(k.n == 1) v += k.c * std::expm1(-k.a*r*r) / r;
        else v += k.c * std::pow(r, k.n - 2) * std::exp(-k.a*r*r);
    }
    return v;
}

double GaussianECP::VlocG(double G, double *dv) const
{
    double v = -4.0*pi*Z / (G*G);
    double d = 4.0*pi*Z / (G*G*G*G);
    for(auto &k : local)
    {
        const double a = k.a;
        const double y = G*G / (4.0*a);
        const double g = std::pow(pi / a, 1.5) * std::exp(-y);
        double f, fy;       // value and derivative with respect to y
        if(k.n == 2)
        {
            f = g;
            fy = -g;
        }
        else if(k.n == 4)
        {
            f = g * (1.5 - y) / a;
            fy = -g * (2.5 - y) / a;
        }
        else
        {
            // h = dawson(sqrt(y))/sqrt(y)
            double h, hy;
            if(y < 0.25)
            {
                double t = 1.0;
                h = 1.0;
                hy = 0.0;
                for(int m = 1;m < 25;m++)
                {
                    t *= -2.0 / (double)(2*m + 1);
                    h += t * std::pow(y, m);
                    hy += m * t * std::pow(y, m - 1);
                }
            }
            else
            {
                h = dawson(std::sqrt(y)) / std::sqrt(y);
                hy = (1.0 - 2.0*y*h - h) / (2.0*y);
            }
            if(k.n == 1)
            {
                f = 2.0*pi/a * h;
                fy = 2.0*pi/a * hy;
            }
            else
            {
                f = pi/(a*a) * (1.0 + (1.0 - 2.0*y)*h);
                fy = pi/(a*a) * ((1.0 - 2.0*y)*hy - 2.0*h);
            }
        }
        v += k.c * f;
        d += k.c * fy / (4.0*a);
    }
    if(dv) *dv = d;
    return v;
}

double GaussianECP::VlocG0(void) const
{
    double sum = 0.0;
    for(auto &k : local)
    {
        if(k.n == 1) sum += k.c * 2.0*pi / k.a;
        if(k.n == 2) sum += k.c * std::pow(pi / k.a, 1.5);
        if(k.n == 3) sum += k.c * 2.0*pi / (k.a*k.a);
        if(k.n == 4) sum += k.c * 1.5 * std::pow(pi, 1.5) * std::pow(k.a, -2.5);
    }
    return sum;
}

EcpTerms GaussianECP::ChannelTerms(int l, double j, bool so) const
{
    EcpTerms t;
    auto it = nonlocal.find(l);
    if(it != nonlocal.end()) t = it->second;
    if(so && l > 0)
    {
        // l.s is l/2 for j=l+1/2 and -(l+1)/2 for j=l-1/2. The file coefficients do not
        // require an additional factor of 2/(2l+1).
        double ls = (j > (double)l) ? 0.5*l : -0.5*(l + 1);
        it = spinorbit.find(l);
        if(it != spinorbit.end()) for(EcpTerm k : it->second)
        {
            k.c *= ls;
            t.push_back(k);
        }
    }
    return t;
}

std::vector<EcpChannel> GaussianECP::Channels(bool so) const
{
    std::vector<EcpChannel> channels;
    int lmax = -1;
    if(!nonlocal.empty()) lmax = nonlocal.rbegin()->first;
    if(so && !spinorbit.empty()) lmax = std::max(lmax, spinorbit.rbegin()->first);
    for(int l = 0;l <= lmax;l++)
    {
        for(int i = ((so && l > 0) ? 0 : 1);i < 2;i++)
        {
            EcpChannel c;
            c.l = l;
            c.j = so ? (l - 0.5 + i) : 0.0;
            c.terms = ChannelTerms(l, c.j, so);
            if(c.terms.size()) channels.push_back(c);
        }
    }
    return channels;
}
