
#pragma once


#include <data_structs.hpp>


CBF *loadReads(
	string readsFile, uint k_len, SEQLIST *assembly, SBF *seed_bf, 	ulong k_num, double fpr, string seed1, uint kMerSize
);

void populateCBF(
	CBF *cbf, string read, SEQLIST *assembly, SBF *seed_bf, ulong k_num, double fpr, string seed1, uint kMerSize
);

float estimateCoverage(SEQLIST *assembly, CBF *cbf, string seed1, uint kMerSize, double fpr);

void markSingleCopy(SEQLIST *assembly, string seed1, uint kMerSize, unsigned hash_num);

void populate(
    const std::string& seq, const std::vector<std::string>& seeds, btllib::CountingBloomFilter16 *cbf
);