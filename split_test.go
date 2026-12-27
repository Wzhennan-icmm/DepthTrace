package main

import (
	"reflect"
	"testing"
)

func TestSplitRegionList(t *testing.T) {
	cases := map[string][]string{
		"chrA:200,001-420,000":                {"chrA:200,001-420,000"},
		"chr1:1,000-2,000,chr2":               {"chr1:1,000-2,000", "chr2"},
		"chr1,chr2,chrX":                      {"chr1", "chr2", "chrX"},
		"1,2,3":                               {"1", "2", "3"},
		"1:5,000-6,000,2:7,000,000-8,000,000": {"1:5,000-6,000", "2:7,000,000-8,000,000"},
		"chr1:1.5M-2M, chr2:100-200":          {"chr1:1.5M-2M", "chr2:100-200"},
		"chrE:1-2:1,000-2,000":                {"chrE:1-2:1,000-2,000"},
	}
	for in, want := range cases {
		if got := splitRegionList(in); !reflect.DeepEqual(got, want) {
			t.Errorf("%q: got %q want %q", in, got, want)
		}
	}
}
