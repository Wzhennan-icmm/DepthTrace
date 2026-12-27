package main

import (
	"encoding/binary"
	"unsafe"
)

// runGo is the portable version of the loops in inflate_amd64.s: it advances
// the first n lanes in turns until one needs attention, and returns the
// number of that lane, or that number + maxLanes if its data is corrupt.
// Positions count from 0 here (lane.ina and outa are 0).
func (z *laneSet) runGo(n int) int {
	for {
		for k := range z.l[:n] {
			L := &z.l[k]
			if L.o > L.lim {
				return k
			}
			w := L.peek0(L.p)
			dst := unsafe.Add(L.out, uintptr(L.o))
			// Up to three literal entries; a match or special symbol stays.
			// s: bits used, in its low six bits.
			e := L.lit[w&litMask]
			st16(dst, e>>16)
			dst = unsafe.Add(dst, e>>8&3)
			w >>= e & 63
			s := e
			e = L.lit[w&litMask]
			st16(dst, e>>16)
			dst = unsafe.Add(dst, e>>8&3)
			w >>= e & 63
			s += e
			e = L.lit[w&litMask]
			if e&eM == 0 {
				st16(dst, e>>16)
				L.p += uint64((s + e) & 63)
				L.o = uint64(uintptr(dst)-uintptr(L.out)) + uint64(e>>8&3)
				continue
			}
			if e&0x40 == 0 {
				length := int(e >> 16 & 0xff)
				w >>= e >> 24 & 63
				d := L.dist[w&distMask]
				// minus the distance; positive if a second table is needed
				back := int(int32(d)>>16) - int(w&(1<<(d&63)-1)>>(d>>8&63))
				if back+length <= 0 {
					copy32(dst, back)
					if length > 32 {
						copy32(unsafe.Add(dst, 32), back)
					}
					L.p += uint64((s+e>>24)&63 + d&63)
					L.o = uint64(uintptr(dst)-uintptr(L.out)) + uint64(length)
					continue
				}
			}
			L.p += uint64(s & 63)
			L.o = uint64(uintptr(dst) - uintptr(L.out))
			if r := L.special(); r != 0 {
				if r < 0 {
					return k + maxLanes
				}
				return k
			}
		}
	}
}

// peek0 is peek for positions that count from 0.
func (L *lane) peek0(p uint64) uint64 {
	return ldu64(unsafe.Add(L.in, uintptr(p>>3))) >> (p & 7)
}

func st16(p unsafe.Pointer, v uint32) {
	binary.LittleEndian.PutUint16((*[2]byte)(p)[:], uint16(v))
}

// special decodes the symbol at L.p, whatever it is: codes that need a second
// table, long matches, matches that overlap their source. It returns 1 for
// the end of the block or an invalid code, without moving on, -1 if the data
// is corrupt, else 0.
func (L *lane) special() int {
	p := L.p
	w := L.peek0(p)
	e := L.lit[w&litMask]
	if v := e >> 16; e&0xff == eX && v >= xSub {
		w >>= litBits
		p += litBits
		e = L.lit[v&0xfff+uint32(w)&(2<<(v>>12&7)-1)]
		if e&eM == 0 {
			*(*byte)(unsafe.Add(L.out, uintptr(L.o))) = byte(e >> 16)
			L.o++
			L.p = p + uint64(e&63)
			return 0
		}
	}
	length, n := int(e>>16&0xff), uint(e>>24&63)
	if e&0xff == eX {
		v := e >> 16
		if v < xLen {
			return 1
		}
		i := v >> 4 & 31
		n = uint(v & 15)
		length = int(lenBase[i]) + int(w>>n&(1<<lenExtra[i]-1))
		n += uint(lenExtra[i])
	}
	p += uint64(n)
	w = L.peek0(p)
	d := L.dist[w&distMask]
	if int32(d) >= 0 {
		if d == dBad {
			return -1
		}
		w >>= distBits
		p += distBits
		if d = L.dist[d>>16+uint32(w)&(1<<(d>>8&15)-1)]; int32(d) >= 0 {
			return -1
		}
	}
	back := int(int32(d)>>16) - int(w&(1<<(d&63)-1)>>(d>>8&63))
	L.p = p + uint64(d&63)
	if L.oend-L.o < uint64(length)+32 { // near the end: with every check
		out, o := L.job.out, int(L.o)
		if o+length > len(out) || o+back < 0 {
			return -1
		}
		for end := o + length; o < end; o++ {
			out[o] = out[o+back]
		}
		L.o = uint64(o)
		return 0
	}
	dst := unsafe.Add(L.out, uintptr(L.o))
	L.o += uint64(length)
	switch {
	case back <= -32:
		for i := 0; i < length; i += 32 {
			copy32(unsafe.Add(dst, i), back)
		}
	case back <= -8:
		for i := 0; i < length; i += 8 {
			t := unsafe.Add(dst, i)
			binary.LittleEndian.PutUint64((*[8]byte)(t)[:], ldu64(unsafe.Add(t, back)))
		}
	default:
		for i := 0; i < length; i++ {
			t := unsafe.Add(dst, i)
			*(*byte)(t) = *(*byte)(unsafe.Add(t, back))
		}
	}
	return 0
}

// copy32 copies 32 bytes to dst from back (< 0) bytes on. All are read before
// the first is written.
func copy32(dst unsafe.Pointer, back int) {
	s := (*[32]byte)(unsafe.Add(dst, back))
	a := binary.LittleEndian.Uint64(s[0:])
	b := binary.LittleEndian.Uint64(s[8:])
	c := binary.LittleEndian.Uint64(s[16:])
	d := binary.LittleEndian.Uint64(s[24:])
	t := (*[32]byte)(dst)
	binary.LittleEndian.PutUint64(t[0:], a)
	binary.LittleEndian.PutUint64(t[8:], b)
	binary.LittleEndian.PutUint64(t[16:], c)
	binary.LittleEndian.PutUint64(t[24:], d)
}
