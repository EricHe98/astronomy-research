# Build from papers/ so all graphics come straight from ../figures/.
TECTONIC ?= tectonic
AAS_URL := https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip
AAS_SHA256 := 008ed27b62a3b1689a256a53893df05080cd01b754b206f4833f864cb16fc25f
BUILD := build
FIGURES := $(wildcard ../figures/fig*.png ../figures/fig*.pdf)

.PHONY: all check clean
.DELETE_ON_ERROR:
all: check

$(BUILD)/aastex702.zip:
	mkdir -p $(BUILD)
	curl --fail --location --retry 3 --silent --show-error -o $@ $(AAS_URL)
	echo "$(AAS_SHA256)  $@" | sha256sum --check -

$(BUILD)/main.pdf: main.tex appendices.tex references.bib $(FIGURES) Makefile $(BUILD)/aastex702.zip
	python3 -c 'from zipfile import ZipFile; ZipFile("$(BUILD)/aastex702.zip").extractall("$(BUILD)", ["aastex702.cls", "aasjournalv7.1.bst"])'
	# The v7.1 style carries a stale year suffix into its reverse pass and
	# doubles the comma before howpublished. Fix only the local style copy.
	sed -e 's/^ITERATE {forward.pass}/& EXECUTE {initialize.extra.label.stuff}/' \
	    -e 's/^  format.title.misc output/  format.title.misc output add.blank/' \
	    $(BUILD)/aasjournalv7.1.bst > $(BUILD)/j0952-aas.bst
	$(TECTONIC) --keep-logs --keep-intermediates -Z search-path=$(BUILD) --outdir $(BUILD) main.tex

check: $(BUILD)/main.pdf
	@test -s $(BUILD)/main.bbl && test -s $(BUILD)/main.log && test -s $(BUILD)/main.blg
	@if grep -Ei "Warning--|error message" $(BUILD)/main.blg; then exit 1; fi
	@if grep -Ei 'undefined (citations|references)|citation .* undefined|reference .* undefined|multiply[ -]defined|Overfull .[hv]box|Missing character:|LaTeX Font Warning:' $(BUILD)/main.log; then exit 1; fi

clean:
	rm -f $(addprefix $(BUILD)/main.,aux bbl blg log out pdf xdv) $(BUILD)/aastex702.cls $(BUILD)/aasjournalv7.1.bst $(BUILD)/j0952-aas.bst $(BUILD)/aastex702.zip
