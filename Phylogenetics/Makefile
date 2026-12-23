# ==============================================================
#  Phylogenetic tree from SSU rRNA sequences
#
#  Species are listed in design.csv, which must have a header row
#  and three columns:
#
#      species_name,common_name,id
#      Homo sapiens,Human,NR_003286.4
#      ...
#
#  Usage:
#      make                      # build the tree, label tips with common names
#      make LABEL=species_name   # label tips with species names instead
#      make view                 # open the PNG
#      make clean                # delete everything make created
#
#  NOTE: if you switch LABEL you must `make clean` first, otherwise make
#  sees the old sequences.fasta is already up to date and won't redo it.
# ==============================================================
# --------------------------------------------------------------
# Settings
# --------------------------------------------------------------
# Which column of design.csv to use as the tip label on the tree.
# "?=" means "use this value unless the user set it on the command line",
# so `make LABEL=species_name` overrides it.
LABEL ?= common_name
# The design file and all the files we will create.
DESIGN  := design.csv
FASTA   := sequences.fasta   # all sequences, headers renamed to our labels
ALIGNED := aligned.fasta     # same sequences, aligned to each other
TREE    := tree.nwk          # tree in Newick text format
IMAGE   := tree.png          # tree as a picture
# --------------------------------------------------------------
# Default target: what you get by typing plain `make`.
# Make builds the FIRST target in the file by default, so this must stay
# at the top. It doesn't create a file called "all", it just depends on
# the things we actually want.
# --------------------------------------------------------------
all: $(IMAGE)
	@echo ""
	@echo "===== Newick tree ====="
	@cat $(TREE)
	@echo ""
	@echo "===== ASCII tree ====="
	@nw_display -w 80 $(TREE)
	@echo ""
	@echo "Tree image saved to $(IMAGE). View it with: make view"
# --------------------------------------------------------------
# Step 1: download each sequence from NCBI and rename its header.
#
# A FASTA record looks like:
#     >NR_003286.4 Homo sapiens RNA, 18S ribosomal 5 (RNA18SN5)...
#     GTCTAGCTAGCTAGC...
#
# Those long headers become the tip labels of the tree, which is ugly,
# so we throw the header away and write our own.
#
# How the recipe works, line by line:
#   tail -n +2          : skip the header row of design.csv
#   while IFS=, read .. : split each line on commas into three variables
#   case $(LABEL) ...   : pick which variable to use as the label
#   tr ' ' '_'          : Newick format can't cope with spaces in names,
#                         so "Homo sapiens" becomes "Homo_sapiens"
#   efetch              : download the sequence from NCBI
#   awk                 : replace line 1 (the header) with our own label,
#                         print every other line (the sequence) unchanged
#   >> $@               : append to the output file ($@ = "sequences.fasta")
#   sleep 1             : be polite to NCBI's servers
#
# Each recipe line runs in its own shell, so the whole loop is one long
# line held together with backslashes.
# --------------------------------------------------------------
$(FASTA): $(DESIGN)
	@echo ">>> Fetching sequences from NCBI..."
	rm -f $@
	tail -n +2 $(DESIGN) | while IFS=, read -r species_name common_name id; do \
		case "$(LABEL)" in \
			species_name) label="$$species_name" ;; \
			common_name)  label="$$common_name" ;; \
			*) echo "LABEL must be species_name or common_name"; exit 1 ;; \
		esac ; \
		label=$$(echo "$$label" | tr ' ' '_') ; \
		echo "    $$id -> $$label" ; \
		efetch -db nucleotide -id "$$id" -format fasta \
			| awk -v name="$$label" 'NR==1 { print ">" name } NR>1 { print }' >> $@ ; \
		sleep 1 ; \
	done
# --------------------------------------------------------------
# Step 2: align the sequences.
#
# The sequences are different lengths and have insertions/deletions
# relative to each other. MAFFT inserts gaps ("-") so that homologous
# positions line up in the same column. A tree can only be built from
# aligned sequences.
#
# $< means "the first prerequisite", i.e. sequences.fasta
# --------------------------------------------------------------
$(ALIGNED): $(FASTA)
	@echo ">>> Aligning with MAFFT..."
	mafft --auto $< > $@
# --------------------------------------------------------------
# Step 3: build the tree with our own script.
#
# build_tree.py computes Jukes-Cantor distances between every pair
# of aligned sequences (skipping columns where either has a gap),
# then runs neighbor-joining on the distance matrix. The Newick
# tree goes to stdout; the distance matrix is printed to stderr so
# you can see it during the build.
# --------------------------------------------------------------
$(TREE): $(ALIGNED) build_tree.py
	@echo ">>> Building tree with build_tree.py..."
	python3 build_tree.py $< > $@
# --------------------------------------------------------------
# Step 4: draw the tree.
#
# nw_display draws the Newick tree as an SVG (-s = SVG mode),
# then ImageMagick's `convert` turns the SVG into a PNG.
# --------------------------------------------------------------
$(IMAGE): $(TREE)
	@echo ">>> Rendering tree to PNG..."
	nw_display -s -w 600 $< > tree.svg
	convert tree.svg $@
	rm -f tree.svg
# --------------------------------------------------------------
# Open the picture in whatever image viewer the system has.
# --------------------------------------------------------------
view: $(IMAGE)
	xdg-open $(IMAGE)
# --------------------------------------------------------------
# Delete everything make created, so the next `make` starts fresh.
# --------------------------------------------------------------
clean:
	rm -f $(FASTA) $(ALIGNED) $(TREE) $(IMAGE) tree.svg
# --------------------------------------------------------------
# "all", "view" and "clean" are not real files. If a file called
# "clean" ever existed in this directory, make would think the clean
# target was already up to date and refuse to run it. .PHONY tells make
# "these targets are commands, not files — always run them".
# --------------------------------------------------------------
.PHONY: all view clean