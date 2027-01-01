//go:build !amd64 && !arm64

package main

const useRans = false

func setRans(bool) {}

func rans32o0(w *ransWork) {}
func rans32o1(w *ransWork) {}
func rans4o0(w *ransWork)  {}
func rans4o1(w *ransWork)  {}
func rans8o0(w *ransWork)  {}
func rans8o1(w *ransWork)  {}

func rans8o0p(a, b *ransWork) {}
func rans8o1p(a, b *ransWork) {}

func fillsym16(tab *uint32, n int, e uint32) {}
