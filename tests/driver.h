// driver.h: the kernels for the test driver, from their own translation units (driver_score.cpp: scoring and screening;
// driver_influence.cpp: the influence matrix); each throws as the core does
#ifndef HYPERCOM_DRIVER_H
#define HYPERCOM_DRIVER_H

#include <cstddef>
#include <vector>
#include "hypercom/grid_args.h"
#include "hypercom/screen_ids.h"
#include "hypercom/threads.h"

// GridScore on the blocks or on Λ: sender and receiver resized to cells x grids and filled
void score_blocks(const hc::GridArgs &x, const double *blocks, size_t nblocks, int passes, int threads, std::vector<double> &sender,
                  std::vector<double> &receiver, hc::InterruptFn check);
void score_lambda(const hc::GridArgs &x, const char *bytes, size_t nbytes, const double *base, size_t nbase, const double *toff, size_t ntoff,
                  const double *D, size_t nD, int p, int passes, int threads, std::vector<double> &sender, std::vector<double> &receiver,
                  hc::InterruptFn check);

// GridScreen on the blocks or on Λ: out[0..3] resized to cells x grids and filled (sender_lo, sender_hi, receiver_lo, receiver_hi)
void screen_blocks(const hc::GridArgs &x, const double *blocks, size_t nblocks, int threads, double id_budget, hc::ScreenIds *kept,
                   std::vector<double> out[4], hc::InterruptFn check);
void screen_lambda(const hc::GridArgs &x, const char *bytes, size_t nbytes, const double *base, size_t nbase, const double *toff, size_t ntoff,
                   const double *D, size_t nD, int p, int threads, double id_budget, hc::ScreenIds *kept, std::vector<double> out[4],
                   hc::InterruptFn check);

// The woodbury factors of R (H's CSC slots, row sums, delta, Z column-major E x N, r) and the cells (0-based nodes, sample ids)
struct InfluenceArgs {
  const int *hp, *hi;
  const double *hx;
  size_t np, nnz, N, E;
  const double *rs, *delta, *Z;
  double r;
  const int *cell, *sample;
  size_t ncell;
  int p;
};

// hc::check_key_bits (influence.h): throws unless p is a key precision memory mode accepts
void check_key_bits(int p);

// hc::fill_block (influence.h) of rows x cols from the factors (cell, sample unused) into out, resized
void fill_check(const InfluenceArgs &x, const std::vector<int> &rows, const std::vector<int> &cols, int threads, std::vector<double> &out,
                hc::InterruptFn check);

// hc::spd_inverse (chol.h) on C in place, panel width `panel` (0: the default); whether C is positive definite, its failing column, rcond
bool spd_inverse_check(std::vector<double> &C, size_t E, int threads, size_t panel, size_t &column, double &rcond, hc::InterruptFn check);

// woodbury's C (lower triangle, E x E) from the factors' hyperedges and delta, and Z = C^-1 Y' D (E x N) from the whole C^-1
void woodbury_c_check(const InfluenceArgs &x, int threads, std::vector<double> &C);
void woodbury_z_check(const InfluenceArgs &x, const std::vector<double> &Cinv, int threads, std::vector<double> &Z);

// Delta from the row sums, the within-sample blocks and Λ's tiles (bytes, base, toff) from the factors, as R makes them
void influence_check(const InfluenceArgs &x, int threads, std::vector<double> &delta, std::vector<double> &blocks, std::vector<char> &bytes,
                     std::vector<double> &base, std::vector<double> &toff, hc::InterruptFn check);

#endif
