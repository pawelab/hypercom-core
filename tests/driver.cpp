// driver.cpp: the core's tests without R or Python. Runs the cases of make_fixtures.R through the core and checks every output bit for
// bit against R HyperCom 0.3.2's, at several thread counts and passes (the outputs depend on neither), with and without kept screening
// ids; remakes the blocks and Λ's tiles from R's woodbury factors; checks fixlog52's 64-bit halves against __int128, the argument
// checks' messages, and the interrupt.
//
//   driver <fixtures_dir> [threads,...]    (default threads 1,2,4)
// A case directory that is missing is skipped with a note (synth is in git; bundled and big are made by make_fixtures.R). Exit status 0
// when every check passes. Build: tests/build.sh (g++, clang, MSVC, sanitizers, test knobs).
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

// Argument checks: the messages R's tests expect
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
  if(c.lambda){
    std::vector<double> D = c.D;
    D[0] = 0;
    expect(message([&]{
             score_lambda(c.args(c.lig, c.rec), c.bytes.data(), c.bytes.size(), c.base.data(), c.base.size(), c.toff.data(), c.toff.size(),
                          D.data(), D.size(), c.p, 1, 1, s, rr, never);
           }) == "grid scoring: D (each cell's row sum in the adjacency) must be positive and finite", "check: lambda D");
    expect(message([&]{
             screen_lambda(c.args(l, r), c.bytes.data(), c.bytes.size() - 8, c.base.data(), c.base.size(), c.toff.data(), c.toff.size(),
                           c.D.data(), c.D.size(), c.p, 1, 0, nullptr, o4, never);
           }) == "grid screening: a ligand or receptor index is out of range (lig: 0-based columns of A, rec: 0-based rows of B)", "check: screen lambda order");
  }
}

// An interrupt that is always pending stops a run that takes longer than one poll
void test_interrupt(const Case &c){
  std::vector<double> s, r;
  bool stopped = false;
  try {
    for(int k = 0; k < 20 && !stopped; ++k) score_blocks(c.args(c.lig, c.rec), c.blocks.data(), c.blocks.size(), 1, 1, s, r, always);
  } catch(const hc::Interrupted &){
    stopped = true;
  }
  expect(stopped, c.name + " interrupt");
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
  for(const char *name : {"synth", "bundled", "big"}){
    Case c;
    if(!load(argv[1], name, c)){
      std::printf("note: no case %s\n", name);
      continue;
    }
    test_score(c, threads);
    test_screen(c, threads);
    test_checks(c);
    if(c.factors) test_influence(c, threads);
    if(std::string(name) == "big") test_interrupt(c);
    std::printf("%s: done (%d checks so far, %d failed)\n", name, checks, failures);
  }
  std::printf("%s: %d checks, %d failed\n", failures ? "FAIL" : "OK", checks, failures);
  return failures ? 1 : 0;
}
