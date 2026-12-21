// Independent sorted-interval reconstruction. Exact arbitrary-precision GMP
// residues. No hashing, limb division, or upstream join engine.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <vector>
using I = mpz_class;
struct Entry {
  I v;
  unsigned a, b, c;
};
int main(int argc, char **argv) {
  assert(argc == 4);
  int h = atoi(argv[1]), k = atoi(argv[2]), t = atoi(argv[3]);
  assert(h > 0 && h < 192 && k >= 7 && k < 210);
  assert(1000 * h + 585 * k - 7000 - t >= 0);
  int e = (1000 * h + 585 * k - 7000 - t) / 1000;
  assert(e >= 0);
  unsigned long long patterns = 0, items = 0, hits = 0;
  std::array<int, 6> b;
  auto run = [&]() {
    ++patterns;
    int B = 0;
    for (int x : b)
      B += x;
    int L = (t - 1000 * h + 1000 * (B + 1) + 584) / 585, m = L + B;
    assert(m > h && m < 240);
    I mod = I(1) << m, mask = mod - 1, lim = I(1) << h;
    I inv;
    if (mod % 3 == 1)
      inv = (2 * mod + 1) / 3;
    else
      inv = (mod + 1) / 3;
    assert((inv * 3 & mask) == 1);
    std::vector<I> p(k);
    p[0] = 1;
    for (int a = 1; a < k; ++a)
      p[a] = (p[a - 1] * 2 * inv) & mask;
    std::array<std::vector<I>, 6> w;
    int prior = 0;
    for (int j = 0; j < 6; j++) {
      w[j].resize(k);
      I c = ((I(1) << b[j]) - 1) << prior;
      for (int a = 1; a < k; a++)
        w[j][a] = (c * p[a]) & mask;
      prior += b[j];
    }
    std::vector<Entry> v;
    v.reserve(k * k * k / 6);
    for (unsigned a = 1; a < unsigned(k - 5); a++)
      for (unsigned c = a + 1; c < unsigned(k - 4); c++)
        for (unsigned d = c + 1; d < unsigned(k - 3); d++)
          v.push_back({(w[0][a] + w[1][c] + w[2][d]) & mask, a, c, d});
    items += v.size();
    std::sort(v.begin(), v.end(),
              [](const Entry &a, const Entry &b) { return a.v < b.v; });
    auto interval = [&](I low, I high, I target, unsigned a, unsigned c,
                        unsigned d) {
      auto it =
          std::lower_bound(v.begin(), v.end(), low,
                           [](const Entry &x, const I &z) { return x.v < z; });
      for (; it != v.end() && it->v <= high; ++it) {
        if (it->c >= a)
          continue;
        I z = (target - it->v) & mask;
        if (z == 0 || z > lim)
          continue;
        hits++;
        std::cout << z << " " << it->a << " " << it->b << " " << it->c << " "
                  << a << " " << c << " " << d;
        for (int x : b)
          std::cout << " " << x;
        std::cout << " " << L << " " << m << "\n";
      }
    };
    for (unsigned a = 4; a < unsigned(k - 2); a++)
      for (unsigned c = a + 1; c < unsigned(k - 1); c++)
        for (unsigned d = c + 1; d < unsigned(k); d++) {
          I target = (-w[3][a] - w[4][c] - w[5][d]) & mask;
          if (target >= lim)
            interval(target - lim, target, target, a, c, d);
          else {
            interval(0, target, target, a, c, d);
            interval(mod + target - lim, mask, target, a, c, d);
          }
        }
  };
  auto walk = [&](auto &&self, int j, int left) -> void {
    if (j == 6) {
      run();
      return;
    }
    for (int x = 0; x <= left; x++) {
      b[j] = 1 + x;
      self(self, j + 1, left - x);
    }
  };
  walk(walk, 0, e);
  auto choose = [](unsigned n, unsigned r) {
    unsigned long long c = 1;
    for (unsigned j = 1; j <= r; ++j)
      c = c * (n + 1 - j) / j;
    return c;
  };
  assert(patterns == choose(e + 6, 6));
  assert(items == patterns * choose(k - 4, 3));
  std::cerr << "patterns=" << patterns << " left_items=" << items
            << " hits=" << hits << "\n";
}
