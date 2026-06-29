#ifndef MSA_CHUNKER_HPP
#define MSA_CHUNKER_HPP

#include <vector>
#include <string>
#include <cassert>
#include <iostream>
#include <algorithm>
#include <limits>
#include <filesystem>
#include <chrono>
#include <iomanip>

#include <htslib/sam.h>
#include <htslib/faidx.h>
#include <htslib/bgzf.h>

using std::vector;
using std::string, std::to_string;
using std::cerr, std::endl, std::flush;
using std::min, std::max;
using std::chrono::high_resolution_clock, std::chrono::duration_cast, std::chrono::milliseconds;
using std::setprecision;
using std::filesystem::path, std::filesystem::exists, std::filesystem::last_write_time, std::filesystem::remove;

//#define MSA_CHUNKER_DEBUG

namespace msa_chunker {
  typedef hts_pos_t msa_pos_t; // type for MSA cols, rows index

  /*
   * load a FASTA MSA with htslib into memory chunk by chunk, but the chunking
   *   is done automatically, hoping for a linear forward scan of the MSA; since
   *   we expect all rows to be processed, we only consider vertical MSA slices
   */
  class msa_chunker {
    private:
      faidx_t *idx = NULL;
      msa_pos_t rows, cols;

    public:
      void hidrate(msa_pos_t startcol, msa_pos_t r, msa_pos_t c, msa_pos_t chunk, vector<char>& block) {
        for (msa_pos_t i = 0; i < r; i++) {
          msa_pos_t out_len;
          char *s_str = faidx_fetch_seq64(idx, faidx_iseq(idx, i), startcol, startcol + chunk - 1, &out_len);
          assert(out_len == chunk);
          for (msa_pos_t j = 0; j < chunk; j++) {
            block[i * c + j] = s_str[j];
          }
          free(s_str);
        }
      }

      msa_chunker() = delete;

      /*
       * index a given (gzipped) FASTA file
       */
      msa_chunker(const string &fastapath, const bool verbose) {
        path fastap(fastapath);
        path fastaindex(fastapath + ".fai");
        path gzip_index(fastapath + ".gzi");
        bool compressed = false;
        {
          BGZF *bgzf = bgzf_open(fastap.c_str(), "r");
          if (bgzf->is_compressed) {
            compressed = true;
          }
          bgzf_close(bgzf);
        }

        if (!exists(fastaindex) or (compressed and !exists(gzip_index))) {
          auto start = high_resolution_clock::now();
          cerr << "Index" << ((compressed) ? "es " : " ") << fastaindex << ((compressed) ? " or \"" + gzip_index.string() + "\"" : "") << " not found, generating the index" << ((compressed) ? "es" : "") << "..." << flush;
          if (fai_build3(fastap.c_str(), fastaindex.c_str(), gzip_index.c_str()) == -1) {
            cerr << "\nERROR: failed to create index" << endl;
            exit(1);
          }
          auto stop = high_resolution_clock::now();
          auto duration = duration_cast<milliseconds>(stop - start);
          cerr << " done" << ((verbose) ? " (" + to_string(duration.count()) + "ms)" : "") << endl;
        } else if (last_write_time(fastaindex) < last_write_time(fastap) or
            (compressed and last_write_time(gzip_index) < last_write_time(fastap))) {
          auto start = high_resolution_clock::now();
          cerr << "Index" << ((compressed) ? "es " : " ") << fastaindex << ((compressed) ? " or \"" + gzip_index.string() + "\" are" : " is") << " older than MSA, regenerating the index" << ((compressed) ? "es" : "") << "..." << flush;
          remove(fastaindex);
          if (compressed and exists(gzip_index))
            remove(gzip_index);
          if (fai_build3(fastap.c_str(), fastaindex.c_str(), gzip_index.c_str()) == -1) {
            cerr << "\nERROR: failed to create index" << endl;
            exit(1);
          }
          auto stop = high_resolution_clock::now();
          auto duration = duration_cast<milliseconds>(stop - start);
          cerr << " done" << ((verbose) ? " (" + to_string(duration.count()) + "ms)" : "") << endl;
        } else {
          cerr << "Index" << ((compressed) ? "es " : " ") << fastaindex << ((compressed) ? " and \"" + gzip_index.string() + "\"" : "") << " found" << endl;
        }

        assert(exists(fastaindex) and (!compressed or exists(gzip_index)));
        if (!(idx = fai_load3(fastap.c_str(), fastaindex.c_str(), gzip_index.c_str(), FAI_NONE))) {
          cerr << "\nERROR: failed to create index" << endl;
          exit(1);
        }

        rows = faidx_nseq(idx);
        int c = -1;
        for (int i = 0; i < rows; i++) {
          const char* seq_name = faidx_iseq(idx, i);
          const msa_pos_t seq_len = faidx_seq_len64(idx, seq_name);
          if (c == -1) {
            c = seq_len;
          } else if (seq_len != c) {
            cerr << "ERROR: MSA has rows of different length! (" << string(seq_name) << ")" << endl;
            exit(1);
          }
        }
        cols = c;
      }

      msa_pos_t get_rows() {
        return rows;
      }

      msa_pos_t get_cols() {
        return cols;
      }

      ~msa_chunker() {
        fai_destroy(idx);
      }
  };
}
#endif 
