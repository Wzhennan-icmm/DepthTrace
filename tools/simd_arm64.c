// NEON versions of the loops in simd.go. tools/gen_simd_arm64.py compiles them
// with clang and writes the machine code into simd_arm64.s, because the
// assembler of Go does not know all the instructions. They must not use the
// stack, call anything, or refer to data.

#include <arm_neon.h>
#include <stdint.h>

typedef int32x4_t v4;
typedef uint32x4_t u4;

// a number the compiler does not know, so that it does not keep vectors made
// of it in memory
static inline uint64_t hide(uint64_t x) {
	__asm__("" : "+r"(x));
	return x;
}

// prefix sums of eight numbers
static inline void prefix8(v4 *a, v4 *b) {
	const v4 z = vdupq_n_s32(0);
	v4 x = *a, y = *b;
	x = vaddq_s32(x, vextq_s32(z, x, 3));
	y = vaddq_s32(y, vextq_s32(z, y, 3));
	x = vaddq_s32(x, vextq_s32(z, x, 2));
	y = vaddq_s32(y, vextq_s32(z, y, 2));
	*a = x;
	*b = vaddq_s32(y, vdupq_laneq_s32(x, 3));
}

int32_t cumsum8(int32_t *dst, const int32_t *src, int64_t n, int32_t run) {
	v4 c = vdupq_n_s32(run);
	for (n >>= 3; n > 0; n--, src += 8, dst += 8) {
		v4 x = vld1q_s32(src), y = vld1q_s32(src + 4);
		prefix8(&x, &y);
		vst1q_s32(dst, vaddq_s32(x, c));
		vst1q_s32(dst + 4, vaddq_s32(y, c));
		c = vaddq_s32(c, vdupq_laneq_s32(y, 3));
	}
	return vgetq_lane_s32(c, 0);
}

typedef struct { uint64_t sum; uint32_t zeros, mn, mx; } stat;
typedef struct { uint64x2_t s, t; u4 z, mn, mx, mn2, mx2; } acc;

static inline acc start(void) {
	acc a;
	a.s = a.t = vdupq_n_u64(0);
	a.z = a.mx = a.mx2 = vdupq_n_u32(0);
	a.mn = a.mn2 = vdupq_n_u32(~0u);
	return a;
}

static inline void take8(acc *a, u4 x, u4 y) {
	a->s = vpadalq_u32(a->s, x);
	a->t = vpadalq_u32(a->t, y);
	a->z = vsubq_u32(a->z, vaddq_u32(vceqzq_u32(x), vceqzq_u32(y)));
	a->mn = vminq_u32(a->mn, x);
	a->mn2 = vminq_u32(a->mn2, y);
	a->mx = vmaxq_u32(a->mx, x);
	a->mx2 = vmaxq_u32(a->mx2, y);
}

static inline void finish(const acc *a, stat *st) {
	st->sum = vaddvq_u64(vaddq_u64(a->s, a->t));
	st->zeros = vaddvq_u32(a->z);
	st->mn = vminvq_u32(vminq_u32(a->mn, a->mn2));
	st->mx = vmaxvq_u32(vmaxq_u32(a->mx, a->mx2));
}

int32_t diffstat8(const int32_t *src, int64_t n, int32_t run, stat *st) {
	v4 c = vdupq_n_s32(run);
	acc a = start();
	for (n >>= 3; n > 0; n--, src += 8) {
		v4 x = vld1q_s32(src), y = vld1q_s32(src + 4);
		prefix8(&x, &y);
		take8(&a, vreinterpretq_u32_s32(vaddq_s32(x, c)), vreinterpretq_u32_s32(vaddq_s32(y, c)));
		c = vaddq_s32(c, vdupq_laneq_s32(y, 3));
	}
	finish(&a, st);
	return vgetq_lane_s32(c, 0);
}

void depstat8(const uint32_t *d, int64_t n, stat *st) {
	acc a = start();
	for (n >>= 3; n > 0; n--, d += 8)
		take8(&a, vld1q_u32(d), vld1q_u32(d + 4));
	finish(&a, st);
}

void add8(int32_t *dst, const int32_t *a, int64_t n) {
	for (n >>= 3; n > 0; n--, dst += 8, a += 8) {
		vst1q_s32(dst, vaddq_s32(vld1q_s32(dst), vld1q_s32(a)));
		vst1q_s32(dst + 4, vaddq_s32(vld1q_s32(dst + 4), vld1q_s32(a + 4)));
	}
}

void sub8(int32_t *dst, const int32_t *a, const int32_t *b, int64_t n) {
	for (n >>= 3; n > 0; n--, dst += 8, a += 8, b += 8) {
		vst1q_s32(dst, vsubq_s32(vld1q_s32(a), vld1q_s32(b)));
		vst1q_s32(dst + 4, vsubq_s32(vld1q_s32(a + 4), vld1q_s32(b + 4)));
	}
}

// returns lost | gained << 32
uint64_t cross8(const int32_t *a, const int32_t *b, int64_t n, int32_t t) {
	const v4 k = vdupq_n_s32(t);
	u4 lost = vdupq_n_u32(0), gained = lost;
	for (n = n >> 3 << 1; n > 0; n--, a += 4, b += 4) {
		u4 x = vcgeq_s32(vld1q_s32(a), k), y = vcgeq_s32(vld1q_s32(b), k);
		lost = vsubq_u32(lost, vbicq_u32(x, y));
		gained = vsubq_u32(gained, vbicq_u32(y, x));
	}
	return vaddvq_u32(lost) | (uint64_t)vaddvq_u32(gained) << 32;
}

// weights of the bits of a byte in every byte
static inline uint8x16_t weights(void) { return vreinterpretq_u8_u64(vdupq_n_u64(hide(0x8040201008040201))); }

// the top bits of 64 bytes that are 0 or 255
static inline uint64_t mask64(uint8x16_t a, uint8x16_t b, uint8x16_t c, uint8x16_t d, uint8x16_t w) {
	uint8x16_t x = vpaddq_u8(vandq_u8(a, w), vandq_u8(b, w)), y = vpaddq_u8(vandq_u8(c, w), vandq_u8(d, w));
	x = vpaddq_u8(x, y);
	x = vpaddq_u8(x, x);
	return vgetq_lane_u64(vreinterpretq_u64_u8(x), 0);
}

static inline uint8x16_t same16(const int32_t *p) {
	uint16x8_t x = vuzp1q_u16(vreinterpretq_u16_u32(vceqq_s32(vld1q_s32(p), vld1q_s32(p - 1))),
				  vreinterpretq_u16_u32(vceqq_s32(vld1q_s32(p + 4), vld1q_s32(p + 3))));
	uint16x8_t y = vuzp1q_u16(vreinterpretq_u16_u32(vceqq_s32(vld1q_s32(p + 8), vld1q_s32(p + 7))),
				  vreinterpretq_u16_u32(vceqq_s32(vld1q_s32(p + 12), vld1q_s32(p + 11))));
	return vuzp1q_u8(vreinterpretq_u8_u16(x), vreinterpretq_u8_u16(y));
}

uint64_t change64(const int32_t *p) {
	return ~mask64(same16(p), same16(p + 16), same16(p + 32), same16(p + 48), weights());
}

void qualbits32(uint32_t *w, const uint8_t *q, int64_t k, uint32_t lo, uint32_t d) {
	const uint8x16_t l = vdupq_n_u8(lo), h = vdupq_n_u8(d), e = weights();
#define IN(p) vcleq_u8(vsubq_u8(vld1q_u8(p), l), h)
	for (; k >= 2; k -= 2, q += 64, w += 2)
		vst1_u64((uint64_t *)w, vcreate_u64(mask64(IN(q), IN(q + 16), IN(q + 32), IN(q + 48), e)));
	if (k > 0) {
		uint8x16_t z = vdupq_n_u8(0);
		*w = (uint32_t)mask64(IN(q), IN(q + 16), z, z, e);
	}
}

// positions 4 i to 4 i + 3: bits x of the word in every number of v
static inline void count4(int32_t *cnt, u4 v, u4 x) {
	vst1q_s32(cnt, vsubq_s32(vld1q_s32(cnt), vreinterpretq_s32_u32(vtstq_u32(v, x))));
}

void bitadd32(int32_t *cnt, const uint32_t *w, int64_t k) {
	const u4 a = vcombine_u32(vcreate_u32(hide(0x0000000200000001)), vcreate_u32(hide(0x0000000800000004)));
	const u4 b = vshlq_n_u32(a, 4), c = vshlq_n_u32(a, 8), d = vshlq_n_u32(a, 12);
	const u4 e = vshlq_n_u32(a, 16), f = vshlq_n_u32(a, 20), g = vshlq_n_u32(a, 24), h = vshlq_n_u32(a, 28);
	for (; k > 0; k--, cnt += 32, w++) {
		const u4 v = vld1q_dup_u32(w);
		count4(cnt, v, a);
		count4(cnt + 4, v, b);
		count4(cnt + 8, v, c);
		count4(cnt + 12, v, d);
		count4(cnt + 16, v, e);
		count4(cnt + 20, v, f);
		count4(cnt + 24, v, g);
		count4(cnt + 28, v, h);
	}
}

void change8(int32_t *d, const int32_t *c, int64_t n, int32_t sign) {
	const v4 s = vdupq_n_s32(sign);
	for (n >>= 3; n > 0; n--, d += 8, c += 8) {
		vst1q_s32(d, vmlaq_s32(vld1q_s32(d), vsubq_s32(vld1q_s32(c), vld1q_s32(c - 1)), s));
		vst1q_s32(d + 4, vmlaq_s32(vld1q_s32(d + 4), vsubq_s32(vld1q_s32(c + 4), vld1q_s32(c + 3)), s));
	}
}

static inline uint8x16_t least16(const int32_t *p, v4 t) {
#define GE(i) vreinterpretq_u16_u32(vcgeq_s32(vld1q_s32(p + i), t))
	uint16x8_t x = vuzp1q_u16(GE(0), GE(4)), y = vuzp1q_u16(GE(8), GE(12));
	return vuzp1q_u8(vreinterpretq_u8_u16(x), vreinterpretq_u8_u16(y));
}

void reach64(uint64_t *w, const int32_t *d, int64_t k, int32_t t) {
	const v4 l = vdupq_n_s32(t);
	const uint8x16_t e = weights();
	for (; k > 0; k--, d += 64, w++)
		vst1_u64(w, vcreate_u64(mask64(least16(d, l), least16(d + 16, l), least16(d + 32, l), least16(d + 48, l), e)));
}
