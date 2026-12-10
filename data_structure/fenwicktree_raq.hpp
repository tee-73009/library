#pragma once
#include "../template/template.hpp"
namespace tee {
template <class Abel> struct BIT_raq {
    Abel UNITY_SUM = 0;
    vector<Abel> dat[2];
    int N;

    explicit BIT_raq(int n, Abel unity = 0) : UNITY_SUM(unity), N(n) {
        init(n);
    }
    void init(int n) {
        for (int iter = 0; iter < 2; ++iter)
            dat[iter].assign(n + 1, UNITY_SUM);
    }

    inline void sub_add(int p, int a, Abel x) {
        for (int i = a; i < (int)dat[p].size(); i |= i + 1)
            dat[p][i] = dat[p][i] + x;
    }
    inline void add(int a, int b, Abel x) {
        sub_add(0, a, x * (-a));
        sub_add(1, a, x);
        sub_add(0, b, x * b);
        sub_add(1, b, x * (-1));
    }

    inline Abel sub_sum(int p, int a) {
        Abel res = UNITY_SUM;
        for (int i = a - 1; i >= 0; i = (i & (i + 1)) - 1)
            res = res + dat[p][i];
        return res;
    }
    inline Abel sum(int a, int b) {
        return sub_sum(0, b) + sub_sum(1, b) * b - sub_sum(0, a) - sub_sum(1, a) * a;
    }
    int lower_bound(Abel k) {
        ++k;
        int res = 0;
        Abel s0 = UNITY_SUM, s1 = UNITY_SUM;  // dat[0], dat[1] の [0,res) の接頭辞和
        int i0 = 1;
        while (i0 * 2 <= N) i0 *= 2;
        for (int i = i0; i > 0; i /= 2) {
            int p = res + i;
            if (p > N) continue;
            Abel t0 = s0 + dat[0][p - 1];
            Abel t1 = s1 + dat[1][p - 1];
            if (t0 + t1 * p < k) {   // 先頭 p 個の和が k 未満なら進む
                res = p;
                s0 = t0;
                s1 = t1;
            }
        }
        return res;
    }
    friend ostream& operator<<(ostream& os, BIT_raq bit) {
        for (int i = 0; i < bit.N; i++) {
            os << bit.sum(i, i + 1) << " ";
        }
        return os;
    }
};
}