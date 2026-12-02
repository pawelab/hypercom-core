// driver_influence.cpp: the woodbury influence steps for the test driver (driver.h), from their own translation unit
#include "hypercom/influence.h"
#include "hypercom/chol.h"
#include "driver.h"

void check_key_bits(int p){
  hc::check_key_bits(p);
}

bool spd_inverse_check(std::vector<double> &C, size_t E, int threads, size_t panel, size_t &column, double &rcond, hc::InterruptFn check){
  const hc::SpdInverse res = panel == 0 ? hc::spd_inverse(C.data(), E, threads, check)
                                        : hc::detail::spd_inverse_panel(C.data(), E, threads, check, panel);
  column = res.column;
  rcond = res.rcond;
  return res.positive_definite;
}

void woodbury_c_check(const InfluenceArgs &x, int threads, std::vector<double> &C){
  const hc::Incidence h = hc::node_incidence(x.hp, x.np, x.hi, x.nnz, x.hx, x.nnz, (int) x.N);
  C.assign(x.E * x.E, 0.0);
  hc::woodbury_c(h, x.hp, x.hi, x.hx, x.delta, x.r, threads, C.data(), nullptr);
}

void woodbury_z_check(const InfluenceArgs &x, const std::vector<double> &Cinv, int threads, std::vector<double> &Z){
  const hc::Incidence h = hc::node_incidence(x.hp, x.np, x.hi, x.nnz, x.hx, x.nnz, (int) x.N);
  const std::vector<double> ny = hc::scaled_incidence(h, x.delta);
  Z.assign(x.E * x.N, 0.0);
  hc::woodbury_z(h, ny, Cinv.data(), x.rs, threads, Z.data(), nullptr);
}

void influence_check(const InfluenceArgs &x, int threads, std::vector<double> &delta, std::vector<double> &blocks, std::vector<char> &bytes,
                     std::vector<double> &base, std::vector<double> &toff, hc::InterruptFn check){
  const hc::Incidence h = hc::node_incidence(x.hp, x.np, x.hi, x.nnz, x.hx, x.nnz, (int) x.N);
  delta = hc::woodbury_delta(h, x.rs, x.N, x.r);
  hc::check_factors(h, x.N, x.N, x.E, x.N);
  const std::vector<std::vector<int>> bl = hc::cell_blocks(x.cell, x.ncell, x.sample, x.ncell, h.N, "influence blocks");
  const std::vector<double> ny = hc::scaled_incidence(h, x.delta);
  blocks.assign(hc::blocks_total(bl), 0.0);
  hc::influence_blocks(h, ny, x.Z, x.rs, x.delta, x.r, bl, threads, blocks.data(), check);
  hc::check_key_bits(x.p);
  toff.assign(bl.size(), 0.0);
  base.assign(bl.size(), 0.0);
  const size_t total = hc::lambda_layout(bl, toff.data());
  bytes.assign(total + f2::SLACK, 0);
  hc::influence_lambda(h, ny, x.Z, x.rs, x.delta, x.r, bl, x.p, threads, bytes.data(), toff.data(), base.data(), check);
}

void fill_check(const InfluenceArgs &x, const std::vector<int> &rows, const std::vector<int> &cols, int threads, std::vector<double> &out,
                hc::InterruptFn check){
  const hc::Incidence h = hc::node_incidence(x.hp, x.np, x.hi, x.nnz, x.hx, x.nnz, (int) x.N);
  const std::vector<double> ny = hc::scaled_incidence(h, x.delta);
  out.assign(rows.size() * cols.size(), 0.0);
  hc::fill_block(h, ny, x.Z, x.rs, x.delta, x.r, rows.data(), rows.size(), cols.data(), cols.size(), out.data(), rows.size(), threads, check);
}
