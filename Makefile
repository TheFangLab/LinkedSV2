# LinkedSV 2.0: one statically linked executable built from bundled sources.
#
#   make            build ./linkedsv (static; `make STATIC=0` for a dynamically linked build)
#   make -j8        parallel build
#   make clean
#
# Needs only a C and C++14 compiler. zlib, libdeflate, htslib, fermi-lite and minimap2 are compiled from
# vendor/ (htslib with a fixed configuration: BAM/SAM/CRAM with zlib + libdeflate; no bz2, lzma, network
# access or plugins). The bundled data files (blacklists, repeat consensus sequences) are embedded.

CC       ?= cc
CXX      ?= c++
STATIC   ?= 1
ARCH     := $(shell uname -m)
OS       := $(shell uname -s)
B        := build
HTS_VERSION := 1.22.1

COMPAT   := -DNDEBUG -fno-strict-overflow -fPIC
OPT_C    := -O2 $(COMPAT)
QUIET_C  := -Wno-unused-function -Wno-unused-variable -Wno-unused-but-set-variable -Wno-sign-compare \
            -Wno-misleading-indentation -Wno-unused-result
CXXFLAGS_APP := -std=c++14 -O3 -Wall -Wno-unused-function -pthread $(COMPAT)
LDLIBS   := -lm -lpthread
LDFLAGS  ?=
ifeq ($(STATIC),1)
  LDFLAGS += -static
endif

ZLIB_DIR := vendor/zlib
DEFL_DIR := vendor/libdeflate
HTS_DIR  := vendor/htslib
FML_DIR  := vendor/fermi-lite
MM2_DIR  := vendor/minimap2

# ------------------------------------------------------------------ sources
ZLIB_SRC := $(addprefix $(ZLIB_DIR)/,adler32.c compress.c crc32.c deflate.c gzclose.c gzlib.c gzread.c gzwrite.c \
            infback.c inffast.c inflate.c inftrees.c trees.c uncompr.c zutil.c)
DEFL_SRC := $(addprefix $(DEFL_DIR)/lib/,adler32.c crc32.c deflate_compress.c deflate_decompress.c gzip_compress.c \
            gzip_decompress.c utils.c zlib_compress.c zlib_decompress.c x86/cpu_features.c arm/cpu_features.c)
HTS_SRC  := $(addprefix $(HTS_DIR)/,kfunc.c kstring.c bcf_sr_sort.c bgzf.c errmod.c faidx.c header.c hfile.c hts.c \
            hts_expr.c hts_os.c md5.c multipart.c probaln.c realn.c regidx.c region.c sam.c sam_mods.c simd.c \
            synced_bcf_reader.c vcf_sweep.c tbx.c textutils.c thread_pool.c vcf.c vcfutils.c \
            cram/cram_codecs.c cram/cram_decode.c cram/cram_encode.c cram/cram_external.c cram/cram_index.c \
            cram/cram_io.c cram/cram_stats.c cram/mFILE.c cram/open_trace_file.c cram/pooled_alloc.c \
            cram/string_alloc.c htscodecs/htscodecs/arith_dynamic.c htscodecs/htscodecs/fqzcomp_qual.c \
            htscodecs/htscodecs/htscodecs.c htscodecs/htscodecs/pack.c htscodecs/htscodecs/rANS_static4x16pr.c \
            htscodecs/htscodecs/rANS_static32x16pr.c htscodecs/htscodecs/rANS_static.c htscodecs/htscodecs/rle.c \
            htscodecs/htscodecs/tokenise_name3.c htscodecs/htscodecs/utils.c)
FML_SRC  := $(addprefix $(FML_DIR)/,bfc.c bseq.c bubble.c htab.c ksw.c kthread.c mag.c misc.c mrope.c rld0.c rle.c \
            rope.c unitig.c)
MM2_SRC  := $(addprefix $(MM2_DIR)/,align.c bseq.c lchain.c seed.c format.c hit.c index.c pe.c jump.c options.c \
            ksw2_extd2_sse.c ksw2_exts2_sse.c ksw2_extz2_sse.c ksw2_ll_sse.c kalloc.c kthread.c map.c misc.c \
            sdust.c sketch.c esterr.c splitidx.c)
CORE_CXX := $(wildcard src/core/*.cpp)
CORE_C   := src/core/ref_gaps.c
APP_CXX  := $(wildcard src/*.cpp)

# ------------------------------------------------------------------ flags per library
ZLIB_DEF := -DHAVE_UNISTD_H=1 -DHAVE_STDARG_H=1 -DHAVE_HIDDEN=1 -D_LARGEFILE64_SOURCE=1
FML_DEF  := -Dkt_for=fml_kt_for -Dks_heapdown_uint64_t=fml_ks_heapdown_uint64_t \
            -Dks_heapmake_uint64_t=fml_ks_heapmake_uint64_t -Dks_ksmall_uint64_t=fml_ks_ksmall_uint64_t
MM2_FLAGS := -DHAVE_KALLOC
ifeq ($(filter aarch64 arm64,$(ARCH)),)
  MM2_FLAGS += -msse4.1
else
  MM2_FLAGS += -ftree-vectorize -DKSW_SSE2_ONLY -D__SSE2__ -I$(MM2_DIR)/sse2neon
endif
HTS_INC  := -I$(B)/htslib_gen -I$(HTS_DIR) -I$(ZLIB_DIR) -I$(DEFL_DIR)
APP_INC  := -Isrc -Isrc/core -Ivendor -I$(HTS_DIR) -I$(ZLIB_DIR) -I$(FML_DIR) -I$(MM2_DIR)

obj = $(patsubst %.c,$(B)/$(1)/%.o,$(2))
ZLIB_OBJ := $(call obj,zlib,$(ZLIB_SRC))
DEFL_OBJ := $(call obj,deflate,$(DEFL_SRC))
HTS_OBJ  := $(call obj,hts,$(HTS_SRC))
FML_OBJ  := $(call obj,fml,$(FML_SRC))
MM2_OBJ  := $(call obj,mm2,$(MM2_SRC))
CORE_OBJ := $(patsubst %.cpp,$(B)/app/%.o,$(CORE_CXX)) $(patsubst %.c,$(B)/app/%.o,$(CORE_C))
APP_OBJ  := $(patsubst %.cpp,$(B)/app/%.o,$(APP_CXX)) $(B)/app/embedded_data.o
ALL_OBJ  := $(APP_OBJ) $(CORE_OBJ) $(MM2_OBJ) $(FML_OBJ) $(HTS_OBJ) $(DEFL_OBJ) $(ZLIB_OBJ)

.PHONY: all clean test
all: linkedsv

linkedsv: $(ALL_OBJ)
	$(CXX) $(CXXFLAGS_APP) -o $@ $^ $(LDFLAGS) $(LDLIBS)

# ------------------------------------------------------------------ htslib configuration (replaces ./configure)
HTS_CONF_DEFS := HAVE_LIBZ HAVE_LIBDEFLATE HAVE_DRAND48 HAVE_GMTIME_R HAVE_FSYNC HAVE_GETPAGESIZE HAVE_MMAP \
                 HAVE_POSIX_MEMALIGN HAVE_ATTRIBUTE_CONSTRUCTOR HAVE_INTTYPES_H HAVE_STDINT_H HAVE_STDIO_H \
                 HAVE_STDLIB_H HAVE_STRINGS_H HAVE_STRING_H HAVE_SYS_PARAM_H HAVE_SYS_STAT_H HAVE_SYS_TYPES_H \
                 HAVE_UNISTD_H STDC_HEADERS
ifeq ($(OS),Linux)
  HTS_CONF_DEFS += HAVE_FDATASYNC HAVE_CLOCK_GETTIME_CPUTIME
endif
ifneq ($(filter x86_64 amd64,$(ARCH)),)
  HTS_CONF_DEFS += HAVE_ATTRIBUTE_TARGET_SSSE3 HAVE_BUILTIN_CPU_SUPPORT_SSSE3
endif

$(B)/htslib_gen/config.h:
	@mkdir -p $(dir $@)
	@{ echo '/* generated by the LinkedSV Makefile (replaces htslib configure) */'; \
	  for d in $(HTS_CONF_DEFS); do echo "#define $$d 1"; done; \
	  if [ "$(OS)" = Linux ]; then echo '#define _XOPEN_SOURCE 700'; fi; \
	  echo '#define PACKAGE_NAME "HTSlib"'; echo '#define PACKAGE_TARNAME "htslib"'; \
	  echo '#define PACKAGE_VERSION "$(HTS_VERSION)"'; echo '#define PACKAGE_STRING "HTSlib $(HTS_VERSION)"'; \
	  echo '#define PACKAGE_BUGREPORT "samtools-help@lists.sourceforge.net"'; \
	  echo '#define PACKAGE_URL "http://www.htslib.org/"'; } > $@
	@echo '#define HTS_VERSION_TEXT "$(HTS_VERSION)"' > $(B)/htslib_gen/version.h
	@{ echo '#define HTS_CC "cc"'; echo '#define HTS_CPPFLAGS ""'; \
	  echo '#define HTS_CFLAGS "-O2 (built by the LinkedSV Makefile)"'; echo '#define HTS_LDFLAGS ""'; \
	  echo '#define HTS_LIBS "(bundled zlib + libdeflate)"'; } > $(B)/htslib_gen/config_vars.h

# ------------------------------------------------------------------ compile rules
$(B)/zlib/%.o: %.c
	@mkdir -p $(dir $@)
	$(CC) $(OPT_C) $(QUIET_C) $(ZLIB_DEF) -I$(ZLIB_DIR) -c $< -o $@

$(B)/deflate/%.o: %.c
	@mkdir -p $(dir $@)
	$(CC) $(OPT_C) $(QUIET_C) -I$(DEFL_DIR) -c $< -o $@

$(B)/hts/%.o: %.c $(B)/htslib_gen/config.h
	@mkdir -p $(dir $@)
	$(CC) $(OPT_C) $(QUIET_C) $(HTS_INC) -c $< -o $@

$(B)/fml/%.o: %.c
	@mkdir -p $(dir $@)
	$(CC) $(OPT_C) $(QUIET_C) $(FML_DEF) -I$(ZLIB_DIR) -I$(FML_DIR) -c $< -o $@

$(B)/mm2/%.o: %.c
	@mkdir -p $(dir $@)
	$(CC) $(OPT_C) $(QUIET_C) $(MM2_FLAGS) -I$(ZLIB_DIR) -I$(MM2_DIR) -c $< -o $@

$(B)/app/%.o: %.cpp $(wildcard src/*.h src/core/*.h) $(B)/htslib_gen/config.h
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS_APP) $(APP_INC) -DLINKEDSV_HTS_VERSION='"$(HTS_VERSION)"' -c $< -o $@

$(B)/app/%.o: %.c $(B)/htslib_gen/config.h
	@mkdir -p $(dir $@)
	$(CC) $(OPT_C) -Wall $(APP_INC) -c $< -o $@

# bundled data files, embedded with the assembler's .incbin (see src/embedded_data.h)
EMBED := data/hg19.2D.blacklist.gz data/hg38.2D.blacklist.gz data/hg19_black_list.bed data/b37_black_list.bed \
         data/hg38_black_list.bed data/alternative_contigs.txt data/te_consensus.fa
$(B)/app/embedded_data.o: src/embedded_data.S $(EMBED)
	@mkdir -p $(dir $@)
	$(CC) -c $< -o $@

# ------------------------------------------------------------------ tests
UNIT_OBJ := $(filter-out $(B)/app/src/main.o,$(APP_OBJ)) $(CORE_OBJ) $(MM2_OBJ) $(FML_OBJ) $(HTS_OBJ) $(DEFL_OBJ) $(ZLIB_OBJ)
$(B)/unit_tests: tests/unit_tests.cpp tests/unit_expected.h $(UNIT_OBJ)
	$(CXX) $(CXXFLAGS_APP) $(APP_INC) -Itests -o $@ tests/unit_tests.cpp $(UNIT_OBJ) $(LDFLAGS) $(LDLIBS)

test: linkedsv $(B)/unit_tests
	@mkdir -p $(B)/test_tmp
	$(B)/unit_tests $(B)/test_tmp
	tests/run_tests.sh

clean:
	rm -rf $(B) linkedsv
