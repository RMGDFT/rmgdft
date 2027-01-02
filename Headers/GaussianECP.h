#ifndef RMG_GaussianECP_H
#define RMG_GaussianECP_H 1

#include <map>
#include <string>
#include <vector>

// Semilocal effective core potentials parametrized with gaussians, e.g. the correlation consistent
// ccECPs of L. Mitas and coworkers (https://pseudopotentiallibrary.org)
//
//     V = Vloc(r) + sum_l dV_l(r) P_l + sum_l dVso_l(r) P_l (l.s) P_l
//
// dV_l and dVso_l are sums of c * r^(n-2) * exp(-a*r^2). Vloc also includes -Z/r. Everything needed by
// a plane wave representation can then be evaluated in closed form. Hartree atomic units are used.
//
// Fourier transforms follow the RMG convention f(G) = 4*PI*int r^2 j_l(Gr) f(r) dr.

struct EcpTerm
{
    int n;
    double a;
    double c;
};
typedef std::vector<EcpTerm> EcpTerms;

double EcpRadial(const EcpTerms &t, double r);

// Integral of r^2 j_l(G*r) j_l(K*r) V(r). If dl = +1 or -1 then j_l(G*r) is replaced by
// r*j_{l+1}(G*r) or r*j_{l-1}(G*r) which is what is required for the stress.
double EcpKernel(const EcpTerms &t, int l, double G, double K, int dl = 0);

// One angular momentum channel in separable form
//
//     dV = sum_n D[n] |beta_n Ylm><beta_n Ylm|
//
// The projectors are obtained by diagonalizing the exact kernel for |G| < gmax so that
// |<psi| dV - dV_separable |psi>| <= tol * <psi| (1 + T/T0)^3 |psi>  for any psi with that cutoff
// where T is the kinetic energy and T0 is 5 Ha. Components close to the cutoff are not important.
class EcpChannel
{
public:
    int l = 0;
    double j = 0.0;                         // Only used for spin-orbit
    EcpTerms terms;
    std::vector<double> D;                  // Coefficient of each projector
    std::vector<double> node;               // Quadrature points in G
    std::vector<double> w;                  // Expansion coefficients w[n*node.size() + i]

    void Build(double gmax, double tol);
    int size(void) const { return (int)D.size(); }

    // Evaluates all projectors at a single G or r with results placed in f[0:size()-1]
    void BetaG(double G, int dl, double *f) const;
    void BetaR(double r, double *f) const;
};

class GaussianECP
{
public:
    std::string symbol;
    double Z = 0.0;                         // Valence charge
    int ncore = 0;                          // Number of core electrons removed
    EcpTerms local;
    std::map<int, EcpTerms> nonlocal;       // V_l - Vloc
    std::map<int, EcpTerms> spinorbit;      // Radial prefactor of l.s

    // Parses the contents of an NWChem format ecp file. Throws std::runtime_error if invalid.
    void Parse(const std::string &contents);

    double VlocR(double r) const;
    // V(G) for G > 0. If dv is not NULL it is set to dV/d(G^2)
    double VlocG(double G, double *dv) const;
    // Limit of V(G) + 4*PI*Z/G^2 as G goes to zero
    double VlocG0(void) const;

    // Returns the radial terms for a given l. If so is true j = l +- 1/2 must be specified as well
    EcpTerms ChannelTerms(int l, double j, bool so) const;
    std::vector<EcpChannel> Channels(bool so) const;
};


// Self consistent, non-relativistic and spin unpolarized pseudo atom.
struct PseudoAtomState
{
    int n = 0;                              // Principal quantum number, label only
    int l = 0;
    double j = 0.0;                            // Zero if not j resolved
    double occ = 0.0;
    std::vector<double> vion;               // Ionic potential seen by this state
    std::vector<double> u;                  // On output r * radial wavefunction
    double energy = 0.0;
};

// The r array must be a logarithmic grid. iexc = 3 for PZ81 or 4 for PBE. On output rho
// integrates to the number of electrons as int 4*PI*r^2*rho. Returns false if it failed to converge.
bool SolvePseudoAtom(std::vector<PseudoAtomState> &states, std::vector<double> &r, int iexc,
                     std::vector<double> &rho, double &etot);

#endif
