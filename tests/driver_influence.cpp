// driver_influence.cpp: the woodbury influence steps for the test driver (driver.h), from their own translation unit
#include "hypercom/influence.h"
#include "driver.h"

void check_key_bits(int p){
  hc::check_key_bits(p);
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
