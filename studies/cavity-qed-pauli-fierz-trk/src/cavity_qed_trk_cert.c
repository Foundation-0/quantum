/* Integer certificates for one matter oscillator and one photon mode.
 * Supply m, c, lambda, Fock dimension N and occupied level n, tab separated.
 * --check takes the same five columns followed by the eight output columns.
 * For scale s > 0 these represent frequencies m/s^2, c/s^2 and coupling
 * lambda/s. Columns are in the corresponding integer units.
 */
#define _POSIX_C_SOURCE 200809L
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

typedef __int128 Integer;

enum { TRK, DEFECT, PIVOT, PF_DET, OMITTED_DET, P_NUM, P_DEN, QP_NUM, COUNT };
typedef struct { Integer value[COUNT]; } Certificate;
typedef struct { int64_t m, c, lambda, levels, n; } Input;
enum { LIMIT = 65536, MAX_COUPLING = 134217728 };

/* One fraction-free Bareiss step. The previous pivot is 1 for a 2x2 matrix. */
static Integer bareiss(int64_t a, int64_t b, int64_t h)
{
    return (Integer)a * h - (Integer)b * b;
}

/* The range check precedes every product. The first pivot is below 2^55,
 * |b| <= 2^43 and the largest determinant term after rescaling is < 2^103.
 * The variance product numerator is < 2^89. */
static bool calculate(Input x, Certificate *out)
{
    const int64_t m = x.m, c = x.c, l = x.lambda, N = x.levels, n = x.n;
    if (m < 1 || m > LIMIT || c < 1 || c > LIMIT || N < 1 || N > LIMIT ||
        n < 0 || n >= N || l < -MAX_COUPLING || l > MAX_COUPLING)
        return false;

    /* Twice the squared q matrix elements are n+1 and n. In the diagonal
     * double commutator their energy gaps have opposite signs. */
    const int64_t up = n + 1 < N ? n + 1 : 0;
    const Integer trk = (Integer)c * up - (Integer)c * n;
    const Integer defect = trk - c;
    if (defect != (n + 1 == N ? -(Integer)N * c : 0))
        return false;

    /* Rescale the matter coordinate by 1/sqrt(m), then restore the
     * factor m in the determinant. Both leading minors must be positive. */
    const int64_t a = m + l * l, b = l * c, h = c * c;
    const Integer full = m * bareiss(a, b, h);
    const Integer omitted = m * bareiss(m, b, h);
    const Integer d = (Integer)m * (l * l);
    if (a <= 0 || full <= 0 || full != (Integer)(m * m) * h ||
        omitted != full - d * h)
        return false;

    /* 4 Var(p)^2 = num/den, 4 Var(q) Var(p) = product/(m den). */
    const int64_t t = m + c;
    const Integer num = t * t, den = num + d;
    const Integer product = t * (m * t + d);
    if (num > den || product < m * den || product - m * den != c * d)
        return false;

    *out = (Certificate){{
        [TRK] = trk, [DEFECT] = defect, [PIVOT] = a,
        [PF_DET] = full, [OMITTED_DET] = omitted,
        [P_NUM] = num, [P_DEN] = den, [QP_NUM] = product
    }};
    return true;
}

static bool verify(Input x, const Certificate *claim)
{
    Certificate actual;
    if (!calculate(x, &actual))
        return false;
    for (int i = 0; i < COUNT; ++i)
        if (actual.value[i] != claim->value[i])
            return false;
    return true;
}

/* Up to 37 decimal digits fit in signed 128 bits, including before negation. */
static bool field(int ch, bool last, Integer *result)
{
    const bool negative = ch == '-';
    if (negative)
        ch = getchar();
    Integer value = 0;
    int digits = 0;
    while ('0' <= ch && ch <= '9') {
        if (++digits > 37)
            return false;
        value = 10 * value + (ch - '0');
        ch = getchar();
    }
    *result = negative ? -value : value;
    return digits > 0 && (last ? (ch == '\n' || ch == EOF) : ch == '\t');
}

static void emit(Integer value)
{
    char digits[40];
    int n = 0;
    if (value < 0) {
        putchar('-');
        value = -value;
    }
    do {
        digits[n++] = (char)('0' + value % 10);
        value /= 10;
    } while (value);
    while (n)
        putchar(digits[--n]);
}

static bool process(bool checking)
{
    int ch;
    bool any = false;
    while ((ch = getchar()) != EOF) {
        any = true;
        int64_t fields[5];
        for (int i = 0; i < 5; ++i) {
            Integer v;
            if (!field(i ? getchar() : ch, i == 4 && !checking, &v) ||
                v < INT64_MIN || v > INT64_MAX)
                return false;
            fields[i] = (int64_t)v;
        }
        Input x = {fields[0], fields[1], fields[2], fields[3], fields[4]};
        Certificate cert;
        if (checking) {
            for (int i = 0; i < COUNT; ++i)
                if (!field(getchar(), i == COUNT - 1, &cert.value[i]))
                    return false;
            if (!verify(x, &cert))
                return false;
        } else {
            if (!calculate(x, &cert))
                return false;
            for (int i = 0; i < COUNT; ++i) {
                emit(cert.value[i]);
                putchar(i == COUNT - 1 ? '\n' : '\t');
            }
        }
    }
    return any && !ferror(stdin) && !ferror(stdout) && fflush(stdout) == 0;
}

static uint32_t next_word(uint32_t *seed)
{
    uint32_t x = *seed;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    return *seed = x;
}

static int benchmark(void)
{
    enum { SIZE = 1024, ROUNDS = 20000000 };
    static struct { Input x; Certificate cert; } data[SIZE];
    uint32_t seed = 42;
    for (int i = 0; i < SIZE; ++i) {
        Input x;
        x.m = 1 + next_word(&seed) % LIMIT;
        x.c = 1 + next_word(&seed) % LIMIT;
        x.lambda = (int64_t)(next_word(&seed) % (2 * MAX_COUPLING + 1)) - MAX_COUPLING;
        x.levels = 1 + next_word(&seed) % LIMIT;
        x.n = i % 2 ? x.levels - 1 : next_word(&seed) % x.levels;
        data[i].x = x;
        if (!calculate(x, &data[i].cert))
            return 1;
    }

    /* Measure complete valid claims, including bounds and all eight fields.
     * The changing index selects both interior and boundary states. */
    struct timespec start, stop;
    if (clock_gettime(CLOCK_MONOTONIC, &start))
        return 1;
    for (int i = 0; i < ROUNDS; ++i) {
        uint32_t j = next_word(&seed) % SIZE;
        if (!verify(data[j].x, &data[j].cert))
            return 1;
    }
    if (clock_gettime(CLOCK_MONOTONIC, &stop))
        return 1;
    double seconds = (stop.tv_sec - start.tv_sec) + (stop.tv_nsec - start.tv_nsec) * 1e-9;
    if (seconds <= 0)
        return 1;
    printf("checked=%d seconds=%.6f checks_per_second=%.0f\n", ROUNDS, seconds, ROUNDS / seconds);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc == 2 && !strcmp(argv[1], "--bench"))
        return benchmark();
    const bool checking = argc == 2 && !strcmp(argv[1], "--check");
    if (argc != 1 && !checking) {
        fputs("usage: cavity_qed_trk_cert [--check|--bench]\n", stderr);
        return 2;
    }
    if (!process(checking)) {
        fputs("invalid row, certificate mismatch or I/O error\n", stderr);
        return 1;
    }
    return 0;
}
