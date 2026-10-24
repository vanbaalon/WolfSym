// Univariate rational function reconstruction over F_p from values at points.
#pragma once

#include <vector>

#include <flint/nmod_poly.h>

namespace wolfsymb {

// Rational reconstruction of a function given by values at points: returns
// (num, den) with den monic and deg num + deg den < #points, or nullopt.
bool rational_reconstruct(nmod_poly_t num, nmod_poly_t den, const std::vector<ulong>& xs, const std::vector<ulong>& ys,
                          ulong p);

// Fixed interpolation points: barycentric weights, prod (x - x_i) and the matrix of the
// polynomials prod_{j != i} (x - x_j), shared by every reconstruction at these points:
// interpolation is one matrix-vector product (no inversions per call).
class InterpPoints {
public:
    InterpPoints(const ulong* xs, slong n, ulong p);
    ~InterpPoints();
    InterpPoints(const InterpPoints&) = delete;
    InterpPoints& operator=(const InterpPoints&) = delete;
    slong size() const { return n_; }
    ulong modulus() const { return mod_.n; }
    const ulong* points() const { return xs_.data(); }
    void interpolate(nmod_poly_t out, const ulong* ys) const;  // the polynomial of degree < n through (x_i, y_i)
    const nmod_poly_struct* product() const { return M_; }

private:
    slong n_;
    nmod_t mod_;
    std::vector<ulong> xs_, w_;
    std::vector<ulong> qt_;  // n x n: qt_[k * n + i] = coefficient of x^k in prod_{j != i} (x - x_j)
    nmod_poly_t M_;
};

// As above at precomputed points (ys: one value per point).
bool rational_reconstruct(nmod_poly_t num, nmod_poly_t den, const InterpPoints& pts, const ulong* ys);

}  // namespace wolfsymb
