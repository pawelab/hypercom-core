// bench_batch.cpp: time one kernel batch (GridScore on blocks) from raw files, outside R and Python, to compare compilers and hosts
//   bench_batch <dir> <threads> <reps>     dir: dims.txt (n, A_cols, B_rows, G, blocks), blocks.raw, A.raw, B.raw (column-major
//                                           doubles), sample.raw, lig.raw, rec.raw (int32), sender.raw (the expected sender scores)
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#include "driver.h"

template <class T> std::vector<T> read_raw(const std::string &path, size_t n){
  std::vector<T> x(n);
  std::ifstream f(path, std::ios::binary);
  f.read(reinterpret_cast<char *>(x.data()), (std::streamsize) (n * sizeof(T)));
  if(!f) {
    std::fprintf(stderr, "cannot read %s\n", path.c_str());
    std::exit(2);
  }
  return x;
}

int main(int argc, char **argv){
  if(argc < 4){
    std::fprintf(stderr, "usage: bench_batch <dir> <threads> <reps>\n");
    return 2;
  }
  const std::string dir = argv[1];
  const int threads = std::atoi(argv[2]), reps = std::atoi(argv[3]);
  std::ifstream d(dir + "/dims.txt");
  size_t n, ac, br, G, nb;
  d >> n >> ac >> br >> G >> nb;
  const std::vector<double> blocks = read_raw<double>(dir + "/blocks.raw", nb), A = read_raw<double>(dir + "/A.raw", n * ac),
                            B = read_raw<double>(dir + "/B.raw", br * n), want = read_raw<double>(dir + "/sender.raw", n * G);
  const std::vector<int> sample = read_raw<int>(dir + "/sample.raw", n), lig = read_raw<int>(dir + "/lig.raw", G),
                         rec = read_raw<int>(dir + "/rec.raw", G);
  const hc::GridArgs x = {A.data(), n, ac, B.data(), br, n, sample.data(), n, lig.data(), rec.data(), G, G};
  std::printf("%s:", argv[0]);
  double best = 1e9;
  for(int r = 0; r < reps; ++r){
    std::vector<double> s, rc;
    const auto t0 = std::chrono::steady_clock::now();
    score_blocks(x, blocks.data(), blocks.size(), 1, threads, s, rc, nullptr);
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if(std::memcmp(s.data(), want.data(), want.size() * sizeof(double)) != 0){
      std::printf(" WRONG\n");
      return 1;
    }
    best = sec < best ? sec : best;
    std::printf(" %.2f", sec);
  }
  std::printf(" s (min %.2f)\n", best);
  return 0;
}
