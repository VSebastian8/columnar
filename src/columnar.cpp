#include <iostream>
#include <string>
#include <fstream>

#include "msa_chunker.hpp"

int main(int argc, char* argv[]) {
  std::string input = "../eds/experiments/chr19/input/chr19_100.aligned.uppercase.fa";
  std::string output = "../eds/experiments/chr19/input/chr19_100.aligned.uppercase.txt";
  long long matrix_size = 1'000'000'000; // total chars

  msa_chunker::msa_chunker idx(input, true);
  std::cerr << "Input file " << input << "\n";
  std::cerr << "MSA[1.." << idx.get_rows() << "][1.." << idx.get_cols() << "]\n";

  long long cols = idx.get_cols();
  long long r = idx.get_rows();
  long long c = std::min(cols, matrix_size / r);
  std::cerr << "In-memory block matrix " << r << " x " << c << "\n";
  
  std::ofstream(output, std::ios::trunc);
  std::ofstream out(output, std::ios::app);
  out << cols << " " << r << "\n";

  vector<char> block(r * c), block_trans(c * (r + 1));
  // For writting add \n to each column in the transpose matrix
  for(int j = 0; j < c; j++)
    block_trans[j * (r + 1) + r] = '\n';
    for(long long start = 0; start < cols; start += c){
    long long chunk = std::min(c, cols - start);
    idx.hidrate(start, r, c, chunk, block);
    for(int i = 0; i < r; i++)
      for(int j = 0; j < chunk; j++)
        block_trans[j * (r + 1) + i] = block[i * c + j];

    // Write current block 
    out.write(block_trans.data(), chunk * (r + 1));
    // cerr << "Wrote " << chunk << " columns to " << output << "\n";
}
}