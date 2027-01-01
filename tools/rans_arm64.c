// The loops of rans.go for ARM64. tools/gen_simd_arm64.py compiles them with
// clang and writes the machine code into rans_arm64.s. They must not use the
// stack, call anything, or refer to data.
//
// The table entries of 32 states cannot be fetched by a vector instruction
// on these processors, so the states are handled one by one, with
// conditional selects for what cannot be predicted.

#include <arm_neon.h>
#include <stdint.h>

typedef struct {
	const uint8_t *in;
	uint8_t *out;
	const uint32_t *tab;
	int64_t n, part;
	uint64_t bits;
	uint32_t x[32], c[32];
} work;

// next state of Nx16: a word if it is below 1 << 15
static inline uint32_t next16(uint32_t hi, uint32_t e, const uint8_t **in) {
	const uint8_t *p = *in;
	uint32_t y = hi + hi * (e >> 20) + (e >> 8 & 4095);
	uint64_t z = *(const uint16_t *)p | y << 16;
	// the compiler would perhaps make a branch of it
	__asm__("cmp %w[y], #8, lsl #12\n\tcsel %w[y], %w[z], %w[y], lo\n\tadd %[z], %[p], #2\n\tcsel %[p], %[z], %[p], lo"
		: [y] "+r"(y), [p] "+r"(p), [z] "+r"(z) : : "cc");
	*in = p;
	return y;
}

// The state y of 4x8 becomes 1 << 23 or more again: eight bits for each eight
// leading zeros after the first.
static inline uint32_t renew8(uint32_t y, const uint8_t **in) {
	uint64_t v = (uint64_t)y << 32 | __builtin_bswap32(*(const uint32_t *)*in);
	uint64_t k = (__builtin_clz(y) - 1) & 24;
	*in += k >> 3;
	return v << k >> 32;
}

static inline uint32_t next8(uint32_t hi, uint32_t e, const uint8_t **in) {
	return renew8(hi + hi * (e >> 20) + (e >> 8 & 4095), in);
}

void rans32o0(work *w) {
	const uint8_t *in = w->in;
	uint8_t *out = w->out;
	const uint32_t *tab = w->tab;
	for (int64_t n = w->n; n > 0; n--, out += 32) {
#pragma clang loop unroll(disable)
		for (int j = 0; j < 32; j += 4) {
			uint32_t x0 = w->x[j], x1 = w->x[j + 1], x2 = w->x[j + 2], x3 = w->x[j + 3];
			uint32_t e0 = tab[x0 & 4095], e1 = tab[x1 & 4095], e2 = tab[x2 & 4095], e3 = tab[x3 & 4095];
			out[j] = e0;
			out[j + 1] = e1;
			out[j + 2] = e2;
			out[j + 3] = e3;
			w->x[j] = next16(x0 >> 12, e0, &in);
			w->x[j + 1] = next16(x1 >> 12, e1, &in);
			w->x[j + 2] = next16(x2 >> 12, e2, &in);
			w->x[j + 3] = next16(x3 >> 12, e3, &in);
		}
	}
	w->in = in;
	w->out = out;
}

void rans32o1(work *w) {
	const uint8_t *in = w->in;
	uint8_t *out = w->out;
	const uint32_t *tab = w->tab;
	const int64_t part = w->part;
	const uint32_t bits = w->bits, mask = (1u << bits) - 1;
	for (int64_t n = w->n; n > 0; n--, out++) {
		uint8_t *o = out;
#pragma clang loop unroll(disable)
		for (int j = 0; j < 32; j += 2) {
			uint32_t x0 = w->x[j], x1 = w->x[j + 1];
			uint32_t e0 = tab[w->c[j] | (x0 & mask)], e1 = tab[w->c[j + 1] | (x1 & mask)];
			*o = e0;
			o += part;
			*o = e1;
			o += part;
			w->c[j] = (e0 & 255) << 12;
			w->c[j + 1] = (e1 & 255) << 12;
			w->x[j] = next16(x0 >> bits, e0, &in);
			w->x[j + 1] = next16(x1 >> bits, e1, &in);
		}
	}
	w->in = in;
	w->out = out;
}

#define ORDER0(name, next) \
	void name(work *w) { \
		const uint8_t *in = w->in; \
		uint8_t *out = w->out; \
		const uint32_t *tab = w->tab; \
		uint32_t x0 = w->x[0], x1 = w->x[1], x2 = w->x[2], x3 = w->x[3]; \
		for (int64_t n = w->n; n > 0; n--, out += 4) { \
			uint32_t e0 = tab[x0 & 4095], e1 = tab[x1 & 4095], e2 = tab[x2 & 4095], e3 = tab[x3 & 4095]; \
			out[0] = e0; \
			out[1] = e1; \
			out[2] = e2; \
			out[3] = e3; \
			x0 = next(x0 >> 12, e0, &in); \
			x1 = next(x1 >> 12, e1, &in); \
			x2 = next(x2 >> 12, e2, &in); \
			x3 = next(x3 >> 12, e3, &in); \
		} \
		w->x[0] = x0; \
		w->x[1] = x1; \
		w->x[2] = x2; \
		w->x[3] = x3; \
		w->in = in; \
		w->out = out; \
	}

#define ORDER1(name, next) \
	void name(work *w) { \
		const uint8_t *in = w->in; \
		uint8_t *out = w->out; \
		const uint32_t *tab = w->tab; \
		const int64_t part = w->part; \
		const uint32_t bits = w->bits, mask = (1u << bits) - 1; \
		uint32_t x0 = w->x[0], x1 = w->x[1], x2 = w->x[2], x3 = w->x[3]; \
		uint32_t c0 = w->c[0], c1 = w->c[1], c2 = w->c[2], c3 = w->c[3]; \
		for (int64_t n = w->n; n > 0; n--, out++) { \
			uint32_t e0 = tab[c0 | (x0 & mask)], e1 = tab[c1 | (x1 & mask)]; \
			uint32_t e2 = tab[c2 | (x2 & mask)], e3 = tab[c3 | (x3 & mask)]; \
			uint8_t *o = out + 2 * part; \
			out[0] = e0; \
			out[part] = e1; \
			o[0] = e2; \
			o[part] = e3; \
			c0 = (e0 & 255) << 12; \
			c1 = (e1 & 255) << 12; \
			c2 = (e2 & 255) << 12; \
			c3 = (e3 & 255) << 12; \
			x0 = next(x0 >> bits, e0, &in); \
			x1 = next(x1 >> bits, e1, &in); \
			x2 = next(x2 >> bits, e2, &in); \
			x3 = next(x3 >> bits, e3, &in); \
		} \
		w->x[0] = x0; \
		w->x[1] = x1; \
		w->x[2] = x2; \
		w->x[3] = x3; \
		w->c[0] = c0; \
		w->c[1] = c1; \
		w->c[2] = c2; \
		w->c[3] = c3; \
		w->in = in; \
		w->out = out; \
	}

ORDER0(rans4o0, next16)
ORDER1(rans4o1, next16)

ORDER0(rans8o0, next8)

// the tables of order 1, see table8 in rans.go
typedef struct {
	uint8_t sym[4096];
	uint32_t fc[1024];
} table8;

// one symbol from state x; c = the table of the symbol before
#define ONE1(x, c, o) do { \
		uint32_t m = x & 4095, s = c->sym[m], e = c->fc[s]; \
		o = s; \
		c = tab + s; \
		x = renew8((e >> 16) * (x >> 12) + m - (e & 65535), &in); \
	} while (0)

void rans8o1(work *w) {
	const uint8_t *in = w->in;
	uint8_t *out = w->out;
	const table8 *tab = (const table8 *)w->tab;
	const int64_t part = w->part;
	uint32_t x0 = w->x[0], x1 = w->x[1], x2 = w->x[2], x3 = w->x[3];
	const table8 *c0 = tab + (w->c[0] >> 13), *c1 = tab + (w->c[1] >> 13), *c2 = tab + (w->c[2] >> 13), *c3 = tab + (w->c[3] >> 13);
	for (int64_t n = w->n; n > 0; n--, out++) {
		uint8_t *o = out + 2 * part;
		ONE1(x0, c0, out[0]);
		ONE1(x1, c1, out[part]);
		ONE1(x2, c2, o[0]);
		ONE1(x3, c3, o[part]);
	}
	w->c[0] = (c0 - tab) << 13;
	w->c[1] = (c1 - tab) << 13;
	w->c[2] = (c2 - tab) << 13;
	w->c[3] = (c3 - tab) << 13;
	w->x[0] = x0;
	w->x[1] = x1;
	w->x[2] = x2;
	w->x[3] = x3;
	w->in = in;
	w->out = out;
}

// Two streams at a time: the states of one wait for each other's input and
// for the multiplication, which leaves most of the processor idle. The
// registers do not suffice for all, so everything stays in memory between
// the steps.
#define INLINE static inline __attribute__((always_inline))

INLINE void step0(work *w) {
	const uint8_t *in = w->in;
	uint8_t *out = w->out;
	const uint32_t *tab = w->tab;
	uint32_t x0 = w->x[0], x1 = w->x[1], x2 = w->x[2], x3 = w->x[3];
	uint32_t e0 = tab[x0 & 4095], e1 = tab[x1 & 4095], e2 = tab[x2 & 4095], e3 = tab[x3 & 4095];
	out[0] = e0;
	out[1] = e1;
	out[2] = e2;
	out[3] = e3;
	w->x[0] = next8(x0 >> 12, e0, &in);
	w->x[1] = next8(x1 >> 12, e1, &in);
	w->x[2] = next8(x2 >> 12, e2, &in);
	w->x[3] = next8(x3 >> 12, e3, &in);
	w->in = in;
	w->out = out + 4;
}

INLINE void one1(work *w, int j, const uint8_t **in, const uint8_t *tab, uint8_t *o) {
	const table8 *c = (const table8 *)(tab + w->c[j]);
	uint32_t x = w->x[j], m = x & 4095, s = c->sym[m], e = c->fc[s];
	*o = s;
	w->c[j] = s << 13;
	w->x[j] = renew8((e >> 16) * (x >> 12) + m - (e & 65535), in);
}

INLINE void step1(work *w) {
	const uint8_t *in = w->in, *tab = (const uint8_t *)w->tab;
	uint8_t *out = w->out;
	const int64_t part = w->part;
	uint8_t *o = out + 2 * part;
	one1(w, 0, &in, tab, out);
	one1(w, 1, &in, tab, out + part);
	one1(w, 2, &in, tab, o);
	one1(w, 3, &in, tab, o + part);
	w->in = in;
	w->out = out + 1;
}

void rans8o0p(work *w, work *u) {
	for (int64_t n = w->n; n > 0; n--) {
		step0(w);
		step0(u);
	}
}

void rans8o1p(work *w, work *u) {
	for (int64_t n = w->n; n > 0; n--) {
		step1(w);
		step1(u);
	}
}

// e, e + 256, e + 512 ... to n entries, a multiple of 16
void fillsym16(uint32_t *tab, int64_t n, uint32_t e) {
	uint32x4_t a = vdupq_n_u32(e);
	a = vsetq_lane_u32(e + 256, a, 1);
	a = vsetq_lane_u32(e + 512, a, 2);
	a = vsetq_lane_u32(e + 768, a, 3);
	uint32x4_t s = vdupq_n_u32(1024), b = vaddq_u32(a, s);
	s = vshlq_n_u32(s, 1);
	uint32x4_t c = vaddq_u32(a, s), d = vaddq_u32(b, s);
	s = vshlq_n_u32(s, 1);
	for (n >>= 4; n > 0; n--, tab += 16) {
		vst1q_u32(tab, a);
		vst1q_u32(tab + 4, b);
		vst1q_u32(tab + 8, c);
		vst1q_u32(tab + 12, d);
		a = vaddq_u32(a, s);
		b = vaddq_u32(b, s);
		c = vaddq_u32(c, s);
		d = vaddq_u32(d, s);
	}
}
