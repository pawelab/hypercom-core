// driver_score.cpp: the scoring kernel for the test driver (driver.h); also defines the operating-system functions (platform_impl.h)
#include "hypercom/score.h"
#include "hypercom/platform_impl.h"
#include "driver.h"

void score_blocks(const hc::GridArgs &x, const double *blocks, size_t nblocks, int passes, int threads, std::vector<double> &sender,
                  std::vector<double> &receiver, hc::InterruptFn check){
  const hc::GridScore gs(x, blocks, nblocks, passes);
  sender.assign(gs.cells() * x.G, 0.0);
  receiver.assign(gs.cells() * x.G, 0.0);
  gs.run(threads, sender.data(), receiver.data(), check);
}

void score_lambda(const hc::GridArgs &x, const char *bytes, size_t nbytes, const double *base, size_t nbase, const double *toff, size_t ntoff,
                  const double *D, size_t nD, int p, int passes, int threads, std::vector<double> &sender, std::vector<double> &receiver,
                  hc::InterruptFn check){
  const hc::GridScore gs(x, bytes, nbytes, base, nbase, toff, ntoff, D, nD, p, passes);
  sender.assign(gs.cells() * x.G, 0.0);
  receiver.assign(gs.cells() * x.G, 0.0);
  gs.run(threads, sender.data(), receiver.data(), check);
}
