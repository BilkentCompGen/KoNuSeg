#include <loadReads.hpp>


CBF *loadReads(
	string readsFile, uint k_len, SEQLIST *assembly, SBF *seed_bf, 	ulong k_num, double fpr, string seed1,uint kMerSize)
{
	// Variables for reading sequences
	string line, name, content; 
	uint read_counter = 0;

	
	// Calculate the optimal size (m)
	size_t cbfSize = static_cast<size_t>((-1) * (k_num * log(fpr)) / (log(2) * log(2)));

	// Calculate and store the optimal number of hash functions (k)
	uint64_t optHashFunctions = static_cast<uint64_t>(round(((double)cbfSize / k_num) * log(2)));

	// Safety check: ensure at least one hash function is used
	if (optHashFunctions < 1) optHashFunctions = 1;

	cout << "\t\t\t[i] >----------------------------------------" << endl;
	cout << "\t\t\t[i] >CBF Size:    " << cbfSize <<  " counters" << endl;

	// Calculate GB for printing: CBF uses 1 byte per slot
	cout << "\t\t\t[i] >CBF Memory:   " << std::fixed << std::setprecision(4) << (double)cbfSize * sizeof(uint16_t) / (1024.0 * 1024.0 * 1024.0) << " GB" << endl;   // 2 bytes per counter

	cout << "\t\t\t[i] >Optimal Hash Functions: " << optHashFunctions << endl;
	cout << "\t\t\t[i] >----------------------------------------" << endl;

	// Initialize the CBF with the optimized values
	
	//CBF* cbf = new CBF(cbfSize, optHashFunctions);
	
	CBF* cbf = new CBF(cbfSize * sizeof(uint16_t), optHashFunctions);   // counters -> bytes

	ifstream reads(readsFile);

	
	// Get Reads
	while (std::getline(reads, line)) {
		if (line.empty()) continue;

		if (line[0] == '@') {
			// If we have DNA from the previous read, save it now
			if (!content.empty()) {
				populateCBF(cbf, content, assembly, seed_bf, k_num, fpr, seed1, kMerSize);
				content = ""; // Clear for the next read
			}
			
			// Start the new read
			boost::trim_right(line);
			name = line;
			read_counter = 1; 
		}
		else if (line[0] == '+') {
			read_counter = 0; // Stop collecting DNA
		}
		else if (read_counter == 1) {
			// STEP 3: Accumulate multi-line DNA
			boost::trim_right(line);
			content.append(line);
		}
	}

	// Process the very last read
	if (!content.empty()) {
		populateCBF(cbf, content, assembly, seed_bf, k_num, fpr, seed1, kMerSize);
	}

	cout <<"\t\t\t[i] >----------------------------------------" << endl;
	cout <<"\t\t\t[i] >CBF occupancy: " << cbf->get_occupancy() << endl;
	cout <<"\t\t\t[i] >----------------------------------------" << endl;

	cout <<"\t\t\t[i] >----------------------------------------" << endl;
	cout <<"\t\t\t[i] >K-MERS IN BLOOM FILTER: " << k_assembly << endl;
	cout <<"\t\t\t[i] >K-MERS IN COUNTING BLOOM FILTER: " << k_reads << endl;
	// not rounded; too high when the assembly has collapsed repeats, so no longer used as the depth
	cout <<"\t\t\t[i] >READ/ASSEMBLY K-MER RATIO: " << static_cast<float>(k_reads) / k_assembly << endl;
	cout <<"\t\t\t[i] >----------------------------------------" << endl;

	return cbf;
}




void populateCBF(
	CBF *cbf, string read, SEQLIST *assembly, SBF *seed_bf, ulong k_num, double fpr, string seed1,uint kMerSize)
{
	string temp = "";
  	std::vector<std::string> seeds = {seed1};
	if (read.size() >= kMerSize)
	{
		#pragma omp parallel for shared(read, cbf, seed_bf) private(temp) reduction(+:k_reads)
		for (uint j = 0; j <= read.size() - kMerSize; j++)
		{
			temp = read.substr(j, kMerSize);

			auto hit_seeds = seed_bf->contains(temp);

			if (find(hit_seeds[0].begin(), hit_seeds[0].end(), 0) != hit_seeds[0].end())
			{
				populate(temp, seeds, cbf);
				k_reads = k_reads + 1;
			}
		}
	}
}


void populate(const std::string& seq, const std::vector<std::string>& seeds, btllib::CountingBloomFilter16 *cbf)
{
	btllib::SeedNtHash h(seq, seeds, cbf->get_hash_num(), seeds[0].size());
	while (h.roll()) {
		for (unsigned i = 0; i < seeds.size(); i++) {
		// temp array for seed[i]'s hashes
			std::unique_ptr<uint64_t[]> hashes(new uint64_t[cbf->get_hash_num()]);
			std::copy(h.hashes() + i * cbf->get_hash_num(), h.hashes() + (i + 1) * cbf->get_hash_num(), hashes.get());
			cbf->insert(hashes.get());
		}
	}
}

// Count every assembly k-mer in the assembly counting filter (exactly as before),
// record for each k-mer position whether its k-mer occurs once (1 bit per position),
// then free the filter. Runs before the reads are loaded, so the filter is never in
// memory together with the read CBF. 
void markSingleCopy(SEQLIST *assembly, string seed1, uint kMerSize, unsigned hash_num)
{
	std::vector<std::string> seeds = {seed1};
	ulong n_kmers = k_assembly > 0 ? k_assembly : 1;
	long n_seq = assembly->size();

	double acbf_fpr = 0.1;
	size_t acbf_size = static_cast<size_t>((-1) * (n_kmers * log(acbf_fpr)) / (log(2) * log(2)));
	ACBF *acbf = new ACBF(acbf_size, hash_num);     // 1 byte per counter

	cout << "\t\t\t[i] >----------------------------------------" << endl;
	cout << "\t\t\t[i] >Assembly CBF memory: " << std::fixed << std::setprecision(4)
	     << (double)acbf_size / (1024.0 * 1024.0 * 1024.0) << " GB" << endl;

	// pass 1: count every k-mer of the assembly
	#pragma omp parallel for schedule(dynamic)
	for (long idx = 0; idx < n_seq; idx++) {
		const string &seq = assembly->at(idx).data;
		if (seq.size() < kMerSize)
			continue;
		btllib::SeedNtHash h(seq, seeds, hash_num, kMerSize);
		while (h.roll())
			acbf->insert(h.hashes());
	}
	cout << "\t\t\t[i] >Assembly CBF size: " << acbf_size << " counters, " << hash_num << " hash functions" << endl;
	cout << "\t\t\t[i] >Assembly CBF occupancy: " << acbf->get_occupancy() << endl;
	cout << "\t\t\t[i] >Assembly CBF false positive rate: " << acbf->get_fpr() << endl;

	// where each contig's flags start (multiple of 64: no two contigs share a word)
	single_copy_offset.assign(n_seq + 1, 0);
	for (long idx = 0; idx < n_seq; idx++) {
		ulong len = assembly->at(idx).data.size();
		ulong n_pos = len >= kMerSize ? len - kMerSize + 1 : 0;
		single_copy_offset[idx + 1] = single_copy_offset[idx] + ((n_pos + 63) / 64) * 64;
	}
	single_copy_bits.assign(single_copy_offset[n_seq] / 64, 0);

	// pass 2: flag every position whose k-mer occurs exactly once in the assembly
	#pragma omp parallel for schedule(dynamic)
	for (long idx = 0; idx < n_seq; idx++) {
		const string &seq = assembly->at(idx).data;
		if (seq.size() < kMerSize)
			continue;
		btllib::SeedNtHash h(seq, seeds, hash_num, kMerSize);
		while (h.roll()) {
			if (acbf->contains(h.hashes()) == 1) {
				ulong bit = single_copy_offset[idx] + h.get_pos();
				single_copy_bits[bit / 64] |= (1ULL << (bit % 64));
			}
		}
	}
	delete acbf;                                     // freed before the read CBF exists

	cout << "\t\t\t[i] >Single-copy flags memory: "
	     << (double)single_copy_bits.size() * 8 / (1024.0 * 1024.0 * 1024.0) << " GB" << endl;
	cout << "\t\t\t[i] >----------------------------------------" << endl;
}

// Estimate the read depth as the read count of k-mers that occur exactly once
// in the assembly. In single-copy sequence, read count = depth, so collapsed
// repeats (many read copies, one assembly copy) cannot push the estimate up.
//   pass 1: count every assembly k-mer in a small counting Bloom filter
//   pass 2: for k-mers seen once in the assembly, histogram their read counts
//   depth  = median, refined by the mean of counts between 0.5x and 1.5x the median
float estimateCoverage(SEQLIST *assembly, CBF *cbf, string seed1, uint kMerSize, double fpr)
{
	std::vector<std::string> seeds = {seed1};
	unsigned hash_num = cbf->get_hash_num();        // same hashes as the read CBF
	ulong n_kmers = k_assembly > 0 ? k_assembly : 1;
	long n_seq = assembly->size();

	cout << "\t\t\t[i] >----------------------------------------" << endl;
	cout << "\t\t\t[i] >Estimating coverage depth from k-mers that occur once in the assembly" << endl;

	// pass 2: histogram of read counts for k-mers seen once in the assembly
	const unsigned max_count = 65535;
	std::vector<ulong> hist(max_count + 1, 0);
	#pragma omp parallel
	{
		std::vector<ulong> local_hist(max_count + 1, 0);
		#pragma omp for schedule(dynamic)
		for (long idx = 0; idx < n_seq; idx++) {
			const string &seq = assembly->at(idx).data;
			if (seq.size() < kMerSize)
				continue;
			btllib::SeedNtHash h(seq, seeds, hash_num, kMerSize);
			while (h.roll()) {
			    ulong bit = single_copy_offset[idx] + h.get_pos();
			    if (!((single_copy_bits[bit / 64] >> (bit % 64)) & 1ULL))
					continue;
				unsigned count = cbf->contains(h.hashes());
				if (count > 0)                       // same as checkRepeats: count 0 is skipped
					local_hist[count]++;
			}
		}
		#pragma omp critical
		for (unsigned c = 0; c <= max_count; c++)
			hist[c] += local_hist[c];
	}
	
	vector<uint64_t>().swap(single_copy_bits);      // free the single-copy flags
	vector<uint64_t>().swap(single_copy_offset);

	ulong total = 0;
	for (unsigned c = 0; c <= max_count; c++)
		total += hist[c];

	float coverage;
	if (total == 0) {
		coverage = static_cast<float>(k_reads) / n_kmers;
		cerr << "Warning: no k-mer occurs exactly once in the assembly; using the read/assembly "
		     << "k-mer ratio (" << coverage << ") as coverage depth. Consider setting -cov." << endl;
	} else {
		// median
		ulong half = (total + 1) / 2;
		ulong run = 0;
		unsigned median = 1;
		for (unsigned c = 0; c <= max_count; c++) {
			run += hist[c];
			if (run >= half) {
				median = c;
				break;
			}
		}
		// refine: mean of counts between 0.5x and 1.5x the median (fractional depth)
		unsigned lo = (median + 1) / 2;
		unsigned hi = median + median / 2;
		if (hi > max_count)
			hi = max_count;
		double sum = 0.0, n = 0.0;
		for (unsigned c = lo; c <= hi; c++) {
			sum += (double)c * hist[c];
			n += hist[c];
		}
		coverage = n > 0 ? (float)(sum / n) : (float)median;
		cout << "\t\t\t[i] >Single-copy k-mers used: " << total << endl;
		cout << "\t\t\t[i] >Median read count: " << median << endl;
	}
	if (coverage <= 0.0f)
		coverage = 1.0f;                                 // avoid dividing by zero later
	cout << "\t\t\t[i] >Estimated coverage depth: " << coverage << endl;
	cout << "\t\t\t[i] >----------------------------------------" << endl;
	return coverage;
}

