// driver_score.cpp: the grid kernels for the test driver (driver.h), scoring and screening in one translation unit as a host may
// include them; also defines the operating-system functions (platform_impl.h)
#include "hypercom/score.h"
#include "hypercom/screen.h"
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

namespace {

void run_screen(const hc::GridScreen &gs, const hc::GridArgs &x, int threads, double id_budget, hc::ScreenIds *kept, std::vector<double> out[4],
                hc::InterruptFn check){
  for(int k = 0; k < 4; ++k) out[k].assign(gs.cells() * x.G, 0.0);
  gs.run(threads, id_budget, kept, out[0].data(), out[1].data(), out[2].data(), out[3].data(), check);
}

}  // namespace

void screen_blocks(const hc::GridArgs &x, const double *blocks, size_t nblocks, int threads, double id_budget, hc::ScreenIds *kept,
                   std::vector<double> out[4], hc::InterruptFn check){
  run_screen(hc::GridScreen(x, blocks, nblocks), x, threads, id_budget, kept, out, check);
}

void screen_lambda(const hc::GridArgs &x, const char *bytes, size_t nbytes, const double *base, size_t nbase, const double *toff, size_t ntoff,
                   const double *D, size_t nD, int p, int threads, double id_budget, hc::ScreenIds *kept, std::vector<double> out[4],
                   hc::InterruptFn check){
  run_screen(hc::GridScreen(x, bytes, nbytes, base, nbase, toff, ntoff, D, nD, p), x, threads, id_budget, kept, out, check);
}
