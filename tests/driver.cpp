// driver.cpp: the core's tests without R or Python. Runs the cases of make_fixtures.R through the core and checks every output bit for
// bit against R HyperCom 0.3.2's, at several thread counts and passes (the outputs depend on neither), with and without kept screening
// ids; remakes the blocks and Λ's tiles from R's woodbury factors; checks fixlog52's 64-bit halves against __int128, the error
// messages (the size limits on made-up samples, in test builds too), and that an interrupt stops scoring, screening and the influence
// matrix.
//
//   driver <fixtures_dir> [threads,...]    (default threads 1,2,4)
// A case directory that is missing is skipped with a note (synth and small are in git; bundled and big are made by make_fixtures.R).
// Exit status 0 when every check passes. Build: CMakeLists.txt, or tests/build.sh (R's flags, MSVC, sanitizers, test knobs).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "hypercom/f2.h"
#include "hypercom/keys.h"
#include "driver.h"

namespace {

int failures = 0, checks = 0;

void expect(bool ok, const std::string &what){
  ++checks;
  if(!ok){
    ++failures;
    std::printf("FAIL %s\n", what.c_str());
  }
}

template <class T> bool read_array(const std::string &path, std::vector<T> &x){
  std::ifstream f(path, std::ios::binary);
  if(!f) return false;
  f.seekg(0, std::ios::end);
  const std::streamoff bytes = f.tellg();
  f.seekg(0);
  x.resize((size_t) bytes / sizeof(T));
  if(!x.empty()) f.read(reinterpret_cast<char *>(x.data()), (std::streamsize) (x.size() * sizeof(T)));
  return (bool) f;
}

template <class T> std::vector<T> must_read(const std::string &path){
  std::vector<T> x;
  if(!read_array(path, x)) throw std::runtime_error("cannot read " + path);
  return x;
}

std::map<std::string, double> read_meta(const std::string &path){
  std::map<std::string, double> m;
  std::ifstream f(path);
  std::string key;
  double v;
  while(f >> key >> v) m[key] = v;
  return m;
}

// Same bits (NaN included)
bool same(const std::vector<double> &a, const std::vector<double> &b){
  return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

std::string describe(const std::vector<double> &got, const std::vector<double> &want){
  if(got.size() != want.size()) return "size " + std::to_string(got.size()) + " vs " + std::to_string(want.size());
  size_t diff = 0, first = got.size();
  for(size_t k = 0; k < got.size(); ++k){
    if(std::memcmp(&got[k], &want[k], sizeof(double)) != 0){
      if(first == got.size()) first = k;
      ++diff;
    }
  }
  if(diff == 0) return "no entry differs";
  char buf[160];
  std::snprintf(buf, sizeof buf, "%zu of %zu differ, first at %zu: %.17g vs %.17g", diff, got.size(), first, got[first], want[first]);
  return buf;
}

void compare(const std::vector<double> &got, const std::vector<double> &want, const std::string &what){
  const bool ok = same(got, want);
  expect(ok, what + (ok ? "" : ": " + describe(got, want)));
}

bool never(){
  return false;
}

bool always(){
  return true;
}

struct Case {
  std::string name, dir;
  std::map<std::string, double> meta;
  std::vector<double> A, B, blocks, base, toff, D;
  std::vector<int> sample, lig, rec;
  std::vector<char> bytes;
  size_t n = 0, A_cols = 0, B_rows = 0, G = 0;
  int p = 0;
  bool lambda = false;
  // woodbury factors (bundled, big)
  std::vector<int> hp, hi, cell;
  std::vector<double> hx, rs, delta, Z;
  double r = 0;
  bool factors = false;

  std::vector<double> want(const std::string &file) const {
    return must_read<double>(dir + "/" + file + ".f64");
  }

  hc::GridArgs args(const std::vector<int> &ligands, const std::vector<int> &receptors) const {
    return {A.data(), n, A_cols, B.data(), B_rows, n, sample.data(), n, ligands.data(), receptors.data(), ligands.size(), receptors.size()};
  }
};

bool load(const std::string &root, const std::string &name, Case &c){
  c.name = name;
  c.dir = root + "/" + name;
  c.meta = read_meta(c.dir + "/meta.txt");
  if(c.meta.empty()) return false;
  c.n = (size_t) c.meta["n"];
  c.A_cols = (size_t) c.meta["A_cols"];
  c.B_rows = (size_t) c.meta["B_rows"];
  c.G = (size_t) c.meta["G"];
  c.A = must_read<double>(c.dir + "/A.f64");
  c.B = must_read<double>(c.dir + "/B.f64");
  c.blocks = must_read<double>(c.dir + "/blocks.f64");
  c.sample = must_read<int>(c.dir + "/sample.i32");
  c.lig = must_read<int>(c.dir + "/lig.i32");
  c.rec = must_read<int>(c.dir + "/rec.i32");
  c.lambda = c.meta.count("bytes") > 0;
  if(c.lambda){
    c.bytes = must_read<char>(c.dir + "/lambda.bytes.u8");
    c.base = must_read<double>(c.dir + "/lambda.base.f64");
    c.toff = must_read<double>(c.dir + "/lambda.toff.f64");
    c.D = must_read<double>(c.dir + "/lambda.D.f64");
    c.p = (int) c.meta["p"];
  }
  c.factors = c.meta.count("nodes") > 0;
  if(c.factors){
    c.hp = must_read<int>(c.dir + "/H.p.i32");
    c.hi = must_read<int>(c.dir + "/H.i.i32");
    c.hx = must_read<double>(c.dir + "/H.x.f64");
    c.rs = must_read<double>(c.dir + "/rs.f64");
    c.delta = must_read<double>(c.dir + "/delta.f64");
    c.Z = must_read<double>(c.dir + "/Z.f64");
    c.r = must_read<double>(c.dir + "/r.f64")[0];
    c.cell = must_read<int>(c.dir + "/cell.i32");
  }
  return true;
}

void test_score(const Case &c, const std::vector<int> &threads){
  const std::vector<double> ws = c.want("exact.sender"), wr = c.want("exact.receiver");
  for(int t : threads){
    for(int passes = 1; passes <= 3; ++passes){
      std::vector<double> s, r;
      score_blocks(c.args(c.lig, c.rec), c.blocks.data(), c.blocks.size(), passes, t, s, r, never);
      const std::string w = c.name + " exact threads " + std::to_string(t) + " passes " + std::to_string(passes);
      compare(s, ws, w + " sender");
      compare(r, wr, w + " receiver");
    }
  }
  if(!c.lambda) return;
  const std::vector<double> ls = c.want("lambda.sender"), lr = c.want("lambda.receiver");
  for(int t : threads){
    for(int passes = 1; passes <= 3; ++passes){
      std::vector<double> s, r;
      score_lambda(c.args(c.lig, c.rec), c.bytes.data(), c.bytes.size(), c.base.data(), c.base.size(), c.toff.data(), c.toff.size(),
                   c.D.data(), c.D.size(), c.p, passes, t, s, r, never);
      const std::string w = c.name + " memory mode threads " + std::to_string(t) + " passes " + std::to_string(passes);
      compare(s, ls, w + " sender");
      compare(r, lr, w + " receiver");
    }
  }
}

// GridScreen on the case's blocks or on its Λ: out[0..3] resized to cells x grids and filled (sender_lo, sender_hi, receiver_lo,
// receiver_hi)
void screen(const hc::GridArgs &x, const Case &c, bool lambda, int threads, double id_budget, hc::ScreenIds *kept, std::vector<double> out[4],
            hc::InterruptFn check){
  if(lambda){
    screen_lambda(x, c.bytes.data(), c.bytes.size(), c.base.data(), c.base.size(), c.toff.data(), c.toff.size(), c.D.data(), c.D.size(), c.p,
                  threads, id_budget, kept, out, check);
  } else {
    screen_blocks(x, c.blocks.data(), c.blocks.size(), threads, id_budget, kept, out, check);
  }
}

void test_screen(const Case &c, const std::vector<int> &threads){
  std::vector<int> l, r;
  for(size_t g = 0; g < c.G; ++g){
    if(c.lig[g] < 0) continue;
    l.push_back(c.lig[g]);
    r.push_back(c.rec[g]);
  }
  const char *names[4] = {"sender_lo", "sender_hi", "receiver_lo", "receiver_hi"};
  const std::string modes[2] = {"screen", "screen_lambda"};
  for(int lam = 0; lam < (c.lambda ? 2 : 1); ++lam){
    std::vector<double> want[4];
    for(int k = 0; k < 4; ++k) want[k] = c.want(modes[lam] + "." + names[k]);
    hc::ScreenIds kept;
    for(int t : threads){
      // id budgets: one team per thread, teams of about half the threads, one team; kept ids twice (made, then reused)
      const double ids = 2.0 * (double) c.blocks.size();
      const double budgets[3] = {0, ids * 2, ids / 2};
      for(int b = 0; b < 4; ++b){
        std::vector<double> out[4];
        const bool keep = b == 3;
        screen(c.args(l, r), c, lam == 1, t, b < 3 ? budgets[b] : 0, keep ? &kept : nullptr, out, never);
        for(int k = 0; k < 4; ++k){
          compare(out[k], want[k], c.name + " " + modes[lam] + " threads " + std::to_string(t) + " budget " + std::to_string(b) + " " +
                  names[k]);
        }
      }
    }
    kept.release();
  }
}

// The blocks and Λ's tiles remade from R's woodbury factors, and delta from its row sums
void test_influence(const Case &c, const std::vector<int> &threads){
  const InfluenceArgs x = {c.hp.data(), c.hi.data(), c.hx.data(), c.hp.size(), c.hi.size(), (size_t) c.meta.at("nodes"),
                           (size_t) c.meta.at("edges"), c.rs.data(), c.delta.data(), c.Z.data(), c.r, c.cell.data(), c.sample.data(),
                           c.cell.size(), c.p};
  for(int t : threads){
    std::vector<double> delta, blocks, base, toff;
    std::vector<char> bytes;
    influence_check(x, t, delta, blocks, bytes, base, toff, never);
    const std::string w = c.name + " influence threads " + std::to_string(t);
    compare(delta, c.delta, w + " delta");
    compare(blocks, c.blocks, w + " blocks");
    compare(base, c.base, w + " lambda base");
    compare(toff, c.toff, w + " lambda toff");
    expect(bytes == c.bytes, w + " lambda bytes");
  }
}

// Argument checks: the messages the hosts show (the hosts' tests match some of them)
void test_checks(const Case &c){
  auto message = [](auto fn){
    try {
      fn();
    } catch(const std::invalid_argument &e){
      return std::string(e.what());
    } catch(const std::exception &e){
      return std::string("wrong type: ") + e.what();
    }
    return std::string("no error");
  };
  std::vector<int> bad = c.sample;
  bad[0] = 0;
  hc::GridArgs x = c.args(c.lig, c.rec);
  x.sample = bad.data();
  std::vector<double> s, rr, o4[4];
  expect(message([&]{ score_blocks(x, c.blocks.data(), c.blocks.size(), 1, 1, s, rr, never); }) ==
           "grid scoring: sample ids must be whole numbers from 1 to the number of cells", "check: score sample ids");
  expect(message([&]{ score_blocks(c.args(c.lig, c.rec), c.blocks.data(), c.blocks.size() - 1, 1, 1, s, rr, never); }) ==
           "grid scoring: blocks do not match the samples; make them again for these cells", "check: score blocks");
  expect(message([&]{ score_blocks(c.args(c.lig, c.rec), c.blocks.data(), c.blocks.size(), 0, 1, s, rr, never); }) ==
           "grid scoring: passes must be at least 1", "check: passes");
  std::vector<int> l = {(int) c.A_cols}, r = {0};
  expect(message([&]{ score_blocks(c.args(l, r), c.blocks.data(), c.blocks.size(), 1, 1, s, rr, never); }) ==
           "grid scoring: a ligand or receptor index is out of range (lig: 0-based columns of A, rec: 0-based rows of B, both negative for the network grid)", "check: score gene index");
  expect(message([&]{ screen_blocks(c.args(l, r), c.blocks.data(), c.blocks.size(), 1, 0, nullptr, o4, never); }) ==
           "grid screening: a ligand or receptor index is out of range (lig: 0-based columns of A, rec: 0-based rows of B)", "check: screen gene index");
  expect(message([&]{ screen_blocks(x, c.blocks.data(), c.blocks.size(), 1, 0, nullptr, o4, never); }) == "grid screening: sample ids must be whole numbers from 1 to the number of cells",
         "check: screen sample ids");
  // sample ids above the number of cells (they would size the blocks' table)
  std::vector<int> far = c.sample;
  far[0] = (int) c.n + 1;
  x.sample = far.data();
  expect(message([&]{ score_blocks(x, c.blocks.data(), c.blocks.size(), 1, 1, s, rr, never); }) ==
           "grid scoring: sample ids must be whole numbers from 1 to the number of cells", "check: score sample ids above n");
  expect(message([&]{ screen_blocks(x, c.blocks.data(), c.blocks.size(), 1, 0, nullptr, o4, never); }) ==
           "grid screening: sample ids must be whole numbers from 1 to the number of cells", "check: screen sample ids above n");
  // memory mode's key precision p: at most 48 bits, so the keys fit int64 (checked before Λ, so no tiles needed)
  const double one = 1;
  const std::vector<int> l0 = {0}, r0 = {0};
  expect(message([&]{ score_lambda(c.args(l0, r0), nullptr, 0, &one, 1, &one, 1, &one, 1, 49, 1, 1, s, rr, never); }) ==
           "grid scoring: p must be from 0 to 48 (the default is 44)", "check: score p");
  expect(message([&]{ screen_lambda(c.args(l0, r0), nullptr, 0, &one, 1, &one, 1, &one, 1, 49, 1, 0, nullptr, o4, never); }) == "grid screening: p must be from 0 to 48 (the default is 44)",
         "check: screen p");
  expect(message([&]{ check_key_bits(49); }) == "memory mode: p must be from 0 to 48 (the default is 44)", "check: influence p");
  expect(message([&]{ check_key_bits(-1); }) == "memory mode: p must be from 0 to 48 (the default is 44)", "check: influence p negative");
  // the lengths of lig and rec, A's rows and B's columns
  std::vector<int> l2 = {0, 0};
  expect(message([&]{ score_blocks(c.args(l2, r0), c.blocks.data(), c.blocks.size(), 1, 1, s, rr, never); }) ==
           "grid scoring: lig and rec must have the same length (one receptor per ligand)", "check: score lig and rec");
  expect(message([&]{ screen_blocks(c.args(l2, r0), c.blocks.data(), c.blocks.size(), 1, 0, nullptr, o4, never); }) ==
           "grid screening: A needs one row, B one column and sample one id per cell, and lig and rec the same length", "check: screen sizes");
  hc::GridArgs short_a = c.args(l0, r0);
  --short_a.A_rows;
  expect(message([&]{ score_blocks(short_a, c.blocks.data(), c.blocks.size(), 1, 1, s, rr, never); }) ==
           "grid scoring: A needs one row and B one column per cell", "check: score sizes");
  expect(message([&]{ screen_blocks(c.args(l0, r0), c.blocks.data(), c.blocks.size() - 1, 1, 0, nullptr, o4, never); }) ==
           "grid screening: blocks do not match the samples; make them again for these cells", "check: screen blocks");
  if(c.lambda){
    const hc::GridArgs x0 = c.args(l0, r0);
    auto score_with = [&](size_t nbytes, size_t nbase, const std::vector<double> &D, const hc::GridArgs &xa){
      return message([&]{
        score_lambda(xa, c.bytes.data(), nbytes, c.base.data(), nbase, c.toff.data(), c.toff.size(), D.data(), D.size(), c.p, 1, 1, s, rr,
                     never);
      });
    };
    auto screen_with = [&](size_t nbytes, size_t nbase, const std::vector<double> &D, const hc::GridArgs &xa){
      return message([&]{
        screen_lambda(xa, c.bytes.data(), nbytes, c.base.data(), nbase, c.toff.data(), c.toff.size(), D.data(), D.size(), c.p, 1, 0, nullptr,
                      o4, never);
      });
    };
    const std::string lam_short = ": the memory-mode data (lambda) are shorter than these samples need; make them again for these cells";
    const std::string lam_other = ": the memory-mode data (lambda) were made for other samples; make them again for these cells";
    const std::string d_bad = ": D (each cell's row sum in the adjacency) must be positive and finite";
    std::vector<double> D = c.D;
    D[0] = 0;
    expect(score_with(c.bytes.size(), c.base.size(), D, x0) == "grid scoring" + d_bad, "check: score lambda D");
    expect(screen_with(c.bytes.size(), c.base.size(), D, x0) == "grid screening" + d_bad, "check: screen lambda D");
    const std::vector<double> D1(c.D.begin(), c.D.end() - 1);
    expect(score_with(c.bytes.size(), c.base.size(), D1, x0) == "grid scoring: D needs one value per cell", "check: score lambda D count");
    expect(screen_with(c.bytes.size(), c.base.size(), D1, x0) == "grid screening: D needs one value per cell", "check: screen lambda D count");
    expect(score_with(c.bytes.size() - 8, c.base.size(), c.D, x0) == "grid scoring" + lam_short, "check: score lambda bytes");
    expect(screen_with(c.bytes.size() - 8, c.base.size(), c.D, x0) == "grid screening" + lam_short, "check: screen lambda bytes");
    expect(score_with(c.bytes.size(), c.base.size() - 1, c.D, x0) == "grid scoring" + lam_other, "check: score lambda blocks");
    expect(screen_with(c.bytes.size(), c.base.size() - 1, c.D, x0) == "grid screening" + lam_other, "check: screen lambda blocks");
    // A and B: every value of the case's (they hold the logs' arguments), one set to 0
    std::vector<double> A0 = c.A, B0 = c.B;
    A0[1] = 0;
    B0[1] = 0;
    hc::GridArgs xa = x0, xb = x0;
    xa.A = A0.data();
    xb.B = B0.data();
    const std::string advice = " to be positive and finite; use the exact kernels (give more memory)";
    expect(score_with(c.bytes.size(), c.base.size(), c.D, xa) == "grid scoring: memory mode needs every value of A" + advice, "check: score A");
    expect(screen_with(c.bytes.size(), c.base.size(), c.D, xb) == "grid screening: memory mode needs every value of B" + advice,
           "check: screen B");
  }
}

// The size limits, on samples made up for them (A, B and the blocks are never read before the checks throw)
void test_limits(){
  auto message = [](auto fn){
    try {
      fn();
    } catch(const std::exception &e){
      return std::string(e.what());
    }
    return std::string("no error");
  };
  const std::vector<int> l0 = {0}, r0 = {0};
  const double one = 1;
  std::vector<double> s, r, o4[4];
  // one sample of 2.1 million cells: its cells times its squared size pass the rank sums' limit, 9.2e18
  const size_t n = 2100000;
  std::vector<int> sample(n, 1);
  const hc::GridArgs x = {&one, n, 1, &one, 1, n, sample.data(), n, l0.data(), r0.data(), 1, 1};
  const std::string too_big = ": a sample is too big (its cells times the sum of squared sample sizes must stay below 9.2e18); split it into "
                              "smaller samples";
#ifndef HYPERCOM_GRID_MAX
  expect(message([&]{ score_blocks(x, &one, n * n, 1, 1, s, r, never); }) == "grid scoring" + too_big, "check: score rank sum limit");
#endif
  expect(message([&]{ screen_blocks(x, &one, n * n, 1, 0, nullptr, o4, never); }) == "grid screening" + too_big, "check: screen rank sum limit");
#ifdef HYPERCOM_GRID_MAX
  // test builds lower the grid's limit (2^52 entries) to HYPERCOM_GRID_MAX: one sample just above it
  const size_t m = (size_t) std::ceil(std::sqrt((double) HYPERCOM_GRID_MAX));
  const hc::GridArgs xm = {&one, m, 1, &one, 1, m, sample.data(), m, l0.data(), r0.data(), 1, 1};
  expect(message([&]{ score_blocks(xm, &one, m * m, 1, 1, s, r, never); }) ==
           "grid scoring: too many cells (the sum of squared sample sizes must stay below 2^52); split the cells into more samples",
         "check: score grid limit");
#endif
#ifdef HYPERCOM_BUCKET_MAX
  // test builds lower a value range's limit (2^32 - 1 entries) to HYPERCOM_BUCKET_MAX: one sample whose entries are all equal, on one
  // thread and on two
  const size_t e = (size_t) std::ceil(std::sqrt((double) HYPERCOM_BUCKET_MAX)) + 2;
  const std::vector<double> ones(e * e, 1.0);
  const hc::GridArgs xe = {ones.data(), e, 1, ones.data(), 1, e, sample.data(), e, l0.data(), r0.data(), 1, 1};
  const std::string ties = "grid scoring: too many entries of one grid have nearly the same value to rank them; split the cells into "
                           "smaller samples";
  for(int t : {1, 2}){
    expect(message([&]{ score_blocks(xe, ones.data(), e * e, 1, t, s, r, never); }) == ties,
           "check: score bucket limit threads " + std::to_string(t));
  }
#endif
}

// Whether an interrupt that is always pending stops run(reps) (true) while it runs; run(reps) does reps times the work, reps from 1
// growing until a run takes longer than one poll (at most max_reps)
template <class Run> bool interrupted(Run run, size_t max_reps){
  for(size_t reps = 1; reps <= max_reps; reps *= 4){
    try {
      run(reps);
    } catch(const hc::Interrupted &){
      return true;
    }
  }
  return false;
}

// An interrupt stops scoring and screening (the case's grids repeated) at one thread and at the most threads
void test_interrupt(const Case &c, const std::vector<int> &threads){
  std::vector<int> l, r;
  for(size_t g = 0; g < c.G; ++g){
    if(c.lig[g] < 0) continue;
    l.push_back(c.lig[g]);
    r.push_back(c.rec[g]);
  }
  if(l.empty()) return;                 // network grids only: nothing to repeat
  const size_t max_reps = std::max<size_t>(1, ((size_t) 1 << 21) / (c.n * l.size()));  // outputs of at most 2^21 doubles each
  int most = 1;
  for(int t : threads) most = std::max(most, t);
  for(int t : {1, most}){
    const std::string w = c.name + " interrupt threads " + std::to_string(t);
    expect(interrupted([&](size_t reps){
             std::vector<int> lr, rr;
             for(size_t k = 0; k < reps; ++k){
               lr.insert(lr.end(), l.begin(), l.end());
               rr.insert(rr.end(), r.begin(), r.end());
             }
             std::vector<double> s, rc;
             score_blocks(c.args(lr, rr), c.blocks.data(), c.blocks.size(), 1, t, s, rc, always);
           }, max_reps), w + " scoring");
    expect(interrupted([&](size_t reps){
             std::vector<int> lr, rr;
             for(size_t k = 0; k < reps; ++k){
               lr.insert(lr.end(), l.begin(), l.end());
               rr.insert(rr.end(), r.begin(), r.end());
             }
             std::vector<double> out[4];
             screen_blocks(c.args(lr, rr), c.blocks.data(), c.blocks.size(), t, 0, nullptr, out, always);
           }, max_reps), w + " screening");
    if(c.lambda){
      expect(interrupted([&](size_t reps){
               std::vector<int> lr, rr;
               for(size_t k = 0; k < reps; ++k){
                 lr.insert(lr.end(), l.begin(), l.end());
                 rr.insert(rr.end(), r.begin(), r.end());
               }
               std::vector<double> s, rc;
               score_lambda(c.args(lr, rr), c.bytes.data(), c.bytes.size(), c.base.data(), c.base.size(), c.toff.data(), c.toff.size(),
                            c.D.data(), c.D.size(), c.p, 1, t, s, rc, always);
             }, max_reps), w + " memory mode");
    }
  }
}

// An interrupt stops the influence matrix's blocks, at one thread and at the most threads: made-up factors, 4096 hyperedges holding
// every one of 256 nodes, the block of the nodes and the nodes repeated
void test_interrupt_influence(const std::vector<int> &threads){
  const size_t N = 256, E = 4096;
  std::vector<int> hp(E + 1), hi(N * E);
  std::vector<double> hx(N * E, 1.0), rs(N, 1.0), delta(N, 2.0 * E), Z(E * N);
  std::mt19937_64 rng(3);
  for(size_t e = 0; e <= E; ++e) hp[e] = (int) (e * N);
  for(size_t k = 0; k < N * E; ++k) hi[k] = (int) (k % N);
  for(double &z : Z) z = 1.0 + (double) (rng() >> 40) / 16777216.0;
  const InfluenceArgs x = {hp.data(), hi.data(), hx.data(), hp.size(), hi.size(), N, E, rs.data(), delta.data(), Z.data(), 0.5, nullptr,
                           nullptr, 0, f2::KEY_BITS};
  std::vector<int> rows(N);
  for(size_t i = 0; i < N; ++i) rows[i] = (int) i;
  int most = 1;
  for(int t : threads) most = std::max(most, t);
  for(int t : {1, most}){
    expect(interrupted([&](size_t reps){
             std::vector<int> cols;
             for(size_t k = 0; k < reps; ++k) cols.insert(cols.end(), rows.begin(), rows.end());
             std::vector<double> out;
             fill_check(x, rows, cols, t, out, always);
           }, 256), "influence interrupt threads " + std::to_string(t));
  }
}

// FNV-1a of a vector's bytes
uint64_t fnv1a(const std::vector<double> &x){
  uint64_t h = 1469598103934665603ULL;
  const unsigned char *p = reinterpret_cast<const unsigned char *>(x.data());
  for(size_t k = 0; k < x.size() * sizeof(double); ++k) h = (h ^ p[k]) * 1099511628211ULL;
  return h;
}

// A made-up E x E symmetric positive definite matrix, lower triangle: diagonal E, below it multiples of 1/64 from 0 to 7/64 (exact)
std::vector<double> made_up_spd(size_t E, uint64_t seed){
  std::mt19937_64 rng(seed);
  std::vector<double> C(E * E, 0.0);
  for(size_t j = 0; j < E; ++j){
    C[j + j * E] = (double) E;
    for(size_t i = j + 1; i < E; ++i) C[i + j * E] = (double) (rng() >> 61) / 64;
  }
  return C;
}

// hc::spd_inverse on a made-up matrix: the same bits at every thread count and panel width and as fixed below (every compiler, any
// x86-64 or arm64 build that does not fuse multiply-adds), C C^-1 = I; tiny sizes; the stops (not positive definite, singular, interrupt)
void test_chol(const std::vector<int> &threads){
  const size_t E = 203;
  const std::vector<double> C0 = made_up_spd(E, 11);
  std::vector<double> first;
  size_t column;
  double rcond;
  for(int t : threads){
    for(size_t panel : {size_t(0), size_t(4), size_t(32), size_t(256)}){
      std::vector<double> C = C0;
      const bool pd = spd_inverse_check(C, E, t, panel, column, rcond, never);
      const std::string w = "chol made-up threads " + std::to_string(t) + " panel " + std::to_string(panel);
      expect(pd && rcond > 0.5 && rcond < 1, w + ": positive definite, rcond " + std::to_string(rcond));
      if(first.empty()) first = C;
      else compare(C, first, w + " vs first");
    }
  }
  char hash[32];
  std::snprintf(hash, sizeof hash, "%016llx", (unsigned long long) fnv1a(first));
  expect(std::string(hash) == "82959a30e0d20717", std::string("chol made-up bits: hash ") + hash);
  double res = 0;
  bool symmetric = true;
  for(size_t j = 0; j < E; ++j){
    for(size_t i = 0; i < E; ++i){
      double s = 0;
      for(size_t k = 0; k < E; ++k) s += (i >= k ? C0[i + k * E] : C0[k + i * E]) * first[k + j * E];
      res = std::max(res, std::fabs(s - (i == j ? 1.0 : 0.0)));
      symmetric = symmetric && first[i + j * E] == first[j + i * E];
    }
  }
  expect(symmetric, "chol made-up C^-1 symmetric");
  expect(res < 1e-14, "chol made-up C C^-1 = I: max error " + std::to_string(res));

  std::vector<double> c0;
  expect(spd_inverse_check(c0, 0, 2, 0, column, rcond, never) && rcond == 1, "chol E = 0");
  std::vector<double> c1 = {4.0};
  expect(spd_inverse_check(c1, 1, 2, 0, column, rcond, never) && c1[0] == 0.25 && rcond == 1, "chol E = 1");
  std::vector<double> c2 = {4.0, 2.0, 0.0, 2.0};    // [[4, 2], [2, 2]]^-1 = [[0.5, -0.5], [-0.5, 1]]
  expect(spd_inverse_check(c2, 2, 2, 0, column, rcond, never) && c2 == std::vector<double>({0.5, -0.5, -0.5, 1.0}) && rcond == 1.0 / 9,
         "chol E = 2");
  for(size_t e : {size_t(3), size_t(5), size_t(7)}){
    std::vector<double> c = made_up_spd(e, e), d = c;
    expect(spd_inverse_check(c, e, 1, 0, column, rcond, never), "chol E = " + std::to_string(e));
    spd_inverse_check(d, e, 4, 4, column, rcond, never);
    compare(d, c, "chol E = " + std::to_string(e) + " threads 4 panel 4");
  }

  std::vector<double> npd = {1.0, 2.0, 0.0, 1.0};   // [[1, 2], [2, 1]]: pivot 2 is -3
  expect(!spd_inverse_check(npd, 2, 1, 0, column, rcond, never) && column == 2, "chol not positive definite: column 2");
  std::vector<double> nan = {std::nan(""), 0.0, 0.0, 1.0};
  expect(!spd_inverse_check(nan, 2, 1, 0, column, rcond, never) && column == 1, "chol NaN: column 1");
  const double a = 1 - 1e-16;                      // [[1, a], [a, 1]]: pivot 2 is 2^-52, condition number ~1e16
  std::vector<double> sing = {1.0, a, 0.0, 1.0};
  expect(spd_inverse_check(sing, 2, 1, 0, column, rcond, never) && rcond < 2.220446049250313e-16,
         "chol numerically singular: rcond " + std::to_string(rcond));

  int most = 1;
  for(int t : threads) most = std::max(most, t);
  for(int t : {1, most}){
    expect(interrupted([&](size_t reps){
             const size_t e = 1000 * reps;
             std::vector<double> c = made_up_spd(e, 3);
             spd_inverse_check(c, e, t, 0, column, rcond, always);
           }, 4), "chol interrupt threads " + std::to_string(t));
  }
}

// woodbury's C^-1 from the case's factors by hc::spd_inverse: Z = C^-1 Y' D within 1e-12 of R's (R's LAPACK, normwise), the same at
// every thread count
void test_chol_factors(const Case &c, const std::vector<int> &threads){
  const InfluenceArgs x = {c.hp.data(), c.hi.data(), c.hx.data(), c.hp.size(), c.hi.size(), (size_t) c.meta.at("nodes"),
                           (size_t) c.meta.at("edges"), c.rs.data(), c.delta.data(), c.Z.data(), c.r, c.cell.data(), c.sample.data(),
                           c.cell.size(), c.p};
  std::vector<double> C0, first;
  woodbury_c_check(x, 1, C0);
  for(int t : threads){
    std::vector<double> C = C0, Z;
    size_t column;
    double rcond;
    const std::string w = c.name + " chol threads " + std::to_string(t);
    expect(spd_inverse_check(C, x.E, t, 0, column, rcond, never) && rcond > 1e-3, w + ": positive definite");
    if(first.empty()){
      first = C;
      woodbury_z_check(x, C, t, Z);
      double diff = 0, scale = 0;
      for(size_t k = 0; k < Z.size(); ++k){
        diff = std::max(diff, std::fabs(Z[k] - c.Z[k]));
        scale = std::max(scale, std::fabs(c.Z[k]));
      }
      expect(Z.size() == c.Z.size() && diff <= 1e-12 * scale, w + ": Z vs R's, max difference " + std::to_string(diff / scale));
    } else {
      compare(C, first, w + " vs first");
    }
  }
}

// fixlog52 with 64-bit halves (MSVC's arithmetic) against __int128 on every exponent and random mantissas
void test_fixlog(){
#ifdef HYPERCOM_INT128
  std::mt19937_64 rng(5);
  size_t diff = 0;
  for(uint64_t e = 0; e < 0x7FF; ++e){
    for(int k = 0; k < 2000; ++k){
      const uint64_t u = (e << 52) | (rng() >> 12);
      double x;
      std::memcpy(&x, &u, sizeof x);
      if(!(x > 0)) continue;
      if(f2::fixlog52_with<true>(x) != f2::fixlog52_with<false>(x)) ++diff;
    }
  }
  expect(diff == 0, "fixlog52 halves vs __int128: " + std::to_string(diff) + " differ");
#else
  std::printf("note: no __int128, fixlog52 halves checked through the memory-mode cases only\n");
#endif
}

// keys.h's integer division (the GPU's) against this compiler's IEEE division: random normal doubles over all exponents (the fast
// path where the quotient is normal), mantissas near powers of two, and the quotients of the edge exponents (the fallback signal)
void test_div_bits(){
  std::mt19937_64 rng(11);
  size_t diff = 0, fast = 0;
  for(int k = 0; k < 4000000; ++k){
    const uint64_t r1 = rng(), r2 = rng();
    uint64_t bx = (r1 & 0x800FFFFFFFFFFFFFULL) | (((r1 >> 12) % 2046 + 1) << 52);
    uint64_t bf = (r2 & 0x800FFFFFFFFFFFFFULL) | (((k & 1) ? (r2 >> 12) % 2046 + 1 : 1023 + (r2 >> 20) % 64 - 32) << 52);
    if(k % 7 == 0) bx = (bx & ~0xFFFFFFFFFFFFFULL) | ((r1 >> 40) & 0xFF);
    if(k % 11 == 0) bf = (bf & ~0xFFFFFFFFFFFFFULL) | (0xFFFFFFFFFFFFFULL - ((r2 >> 40) & 0xFF));
    double x, f, q;
    std::memcpy(&x, &bx, sizeof x);
    std::memcpy(&f, &bf, sizeof f);
    q = x / f;
    uint64_t want, got;
    std::memcpy(&want, &q, sizeof q);
    if(hc::div_bits(bx, bf, &got)){
      ++fast;
      if(got != want) ++diff;
    } else if(hc::normal_bits(want)){
      ++diff;
    }
  }
  expect(diff == 0 && fast > 1000000, "div_bits vs IEEE division: " + std::to_string(diff) + " differ of " + std::to_string(fast));
}

// keys.h's fixlog52_bits (the GPU's) against f2::fixlog52 on every exponent (subnormals too) and random mantissas
void test_fixlog_bits(){
  std::mt19937_64 rng(7);
  size_t diff = 0;
  for(uint64_t e = 0; e < 0x7FF; ++e){
    for(int k = 0; k < 500; ++k){
      const uint64_t u = (e << 52) | (rng() >> 12);
      double x;
      std::memcpy(&x, &u, sizeof x);
      if(!(x > 0)) continue;
      if(hc::fixlog52_bits(u) != f2::fixlog52(x)) ++diff;
    }
  }
  expect(diff == 0, "fixlog52_bits vs f2::fixlog52: " + std::to_string(diff) + " differ");
}

std::vector<int> parse_threads(const char *s){
  std::vector<int> t;
  std::stringstream ss(s);
  std::string item;
  while(std::getline(ss, item, ',')) t.push_back(std::atoi(item.c_str()));
  return t;
}

}  // namespace

int main(int argc, char **argv){
  if(argc < 2){
    std::fprintf(stderr, "usage: driver <fixtures_dir> [threads,...]\n");
    return 2;
  }
  const std::vector<int> threads = argc > 2 ? parse_threads(argv[2]) : std::vector<int>{1, 2, 4};
  test_fixlog();
  test_div_bits();
  test_fixlog_bits();
  test_limits();
  test_interrupt_influence(threads);
  test_chol(threads);
  for(const char *name : {"synth", "small", "bundled", "big"}){
    Case c;
    if(!load(argv[1], name, c)){
      std::printf("note: no case %s\n", name);
      continue;
    }
    test_score(c, threads);
    test_screen(c, threads);
    test_checks(c);
    if(c.factors){
      test_influence(c, threads);
      test_chol_factors(c, threads);
    }
    test_interrupt(c, threads);
    std::printf("%s: done (%d checks so far, %d failed)\n", name, checks, failures);
  }
  std::printf("%s: %d checks, %d failed\n", failures ? "FAIL" : "OK", checks, failures);
  return failures ? 1 : 0;
}
