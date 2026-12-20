#include <checkRepeats.hpp>

// Regulate CPN to be inside user threshold
bool copyNumberInsideThreshold(float cn, float med, float th)
{	
	if(cn <= med + th && cn >= med - th ){
		if(cn > 0.1){
			return true;
		}
		else{
			return false;		
		}
	}
	else{
		return false;
	}

}

// Create unmerged segments
//void createSegments(
//	CONTIGLIST *Contigs, ofstream* wout, uint k_len, uint min_seg_len, float count_threshold)	
void createSegments(
	CONTIGLIST *Contigs, ofstream* wout, uint k_len, uint min_seg_len, float count_threshold, const string &contig_name, uint32_t contig_idx)
{
	#pragma omp critical
	{	
	
		string currentContig = "";
		uint segStartBase, segEndBase, currentBase;
		float wMedian;
		uint kCount;
		uint gap_len = k_len;
		uint first_check=1;
		
		
		// Initialising variables
		//currentContig = Contigs->at(0).contigName;
		currentContig = contig_name;
		segStartBase = Contigs->at(0).start;
	//	segEndBase = Contigs->at(0).end;
		segEndBase = Contigs->at(0).start + k_len;
		kCount = 1;
		
		//wMedian = Contigs->at(0).numRepeats/coverage_depth;
		wMedian = Contigs->at(0).numRepeats * 1.0f / coverage_depth;

		SEGMENTINFO *valSegment= new SEGMENTINFO();

		// Iterating through kmers
		for (uint i = 1; i < Contigs->size(); i++)
		{	
			if (i< Contigs->size())
			{	

				//if(copyNumberInsideThreshold(Contigs->at(i).numRepeats / coverage_depth, wMedian/kCount, count_threshold) && 
				if(copyNumberInsideThreshold(Contigs->at(i).numRepeats * 1.0f / coverage_depth, wMedian/kCount, count_threshold) &&
					//(Contigs->at(i).end-segEndBase <= gap_len)
					(Contigs->at(i).start + k_len - segEndBase <= gap_len)
				) // Inside the threshold
				{		
						currentBase = Contigs->at(i).start;
						//segEndBase = Contigs->at(i).end;
						segEndBase = Contigs->at(i).start + k_len;
												 	 										 			
						wMedian = wMedian + (Contigs->at(i).numRepeats * 1.0 / coverage_depth * 1.0);
						kCount = kCount + 1;
				}
				else // Outside the threshold or gap too big 
				{
					first_check=0;
					//if (Contigs->at(i).start < segEndBase && Contigs->at(i).contigName.compare(currentContig) == 0 )
					if (Contigs->at(i).start < segEndBase)
					{
						if(i + 1 < Contigs->size() && (Contigs->at(i+1).start - 2) > segStartBase){
							//valSegment->push_back(SegmentInfo(currentContig, segStartBase, segEndBase , wMedian/kCount));
							valSegment->push_back(SegmentInfo(contig_idx, segStartBase, segEndBase , wMedian/kCount));
							*wout<< currentContig << "\t" << segStartBase << "\t" << segEndBase << "\t" << roundCount(wMedian/kCount) << endl;
							segStartBase = segEndBase;
						}											
					}
					else
					{
						if(segEndBase>segStartBase){
						//	valSegment->push_back(SegmentInfo(currentContig, segStartBase, segEndBase, wMedian/kCount));
							valSegment->push_back(SegmentInfo(contig_idx, segStartBase, segEndBase, wMedian/kCount));
							*wout<< currentContig << "\t" << segStartBase << "\t" << segEndBase << "\t" << roundCount(wMedian/kCount) << endl;
							if (i + 1 < Contigs->size()) {
								segStartBase = Contigs->at(i+1).start;
							}
						}
					}

					
					currentBase = Contigs->at(i).start;
					//segEndBase = Contigs->at(i).end;
					segEndBase = Contigs->at(i).start + k_len;
					
					wMedian = (Contigs->at(i).numRepeats * 1.0 / coverage_depth * 1.0);
					kCount = 1;	
				}	
	
			}
		} 	 

		if(segEndBase > segStartBase){
		//	valSegment->push_back(SegmentInfo(currentContig, segStartBase, segEndBase, wMedian/kCount));
			valSegment->push_back(SegmentInfo(contig_idx, segStartBase, segEndBase, wMedian/kCount));
			*wout<< currentContig << "\t" << segStartBase << "\t" << segEndBase << "\t" << roundCount(wMedian/kCount) << endl;
		}
		segTable->push_back(valSegment);
	}
}



// Recursive median filter: each median is written back before the next window
// is taken, so repeat values carry forward and fill gaps between shared k-mers.
void noiseFilter(CONTIGLIST *contigs, uint windowSize)
{
	uint c_size = contigs->size();
	if (windowSize == 0 || c_size < windowSize)
		return;

	vector<uint> window(windowSize);
	for (uint i = 0; i + windowSize <= c_size; i++) {
		for (uint j = 0; j < windowSize; j++)
			window[j] = contigs->at(i + j).numRepeats;    // current (already filtered) values
		sort(window.begin(), window.end());
		contigs->at(i + windowSize / 2).numRepeats = window[windowSize / 2];
	}
}



int query(const std::string& seq, const std::vector<std::string>& seeds, const btllib::CountingBloomFilter16 *cbf)
{
  std::vector<int> repeats(seeds.size(), 0);
	btllib::SeedNtHash h(seq, seeds, cbf->get_hash_num(), seeds[0].size());

		while (h.roll()) {
			for (unsigned i = 0; i < seeds.size(); i++) {
				std::unique_ptr<uint64_t[]> hashes(new uint64_t[cbf->get_hash_num()]);
				std::copy(h.hashes() + i * cbf->get_hash_num(), h.hashes() + (i + 1) * cbf->get_hash_num(), hashes.get());
				const auto count = cbf->contains(hashes.get());
				repeats[i]=(unsigned)count;
			}
		}
	return repeats[0];
}




void checkRepeats(
	SEQLIST *assembly, CBF *cbf, uint kMerSize, string seed1, 
	long double genomeSize, uint windowSize, string outfile_path, uint min_seg_len, float count_threshold)
{	
	// Variables for reading sequences
	string name = "";
	string temp = "";

	uint repeats = 0;
	uint start = 0;
	uint end = 0;
	uint num_elements = assembly->size();
	uint idx;
	std::vector<std::string> seeds = {seed1};
	
	// contig names, stored once; segments only keep the contig's index
	contig_names.resize(num_elements);
	
	for (uint i = 0; i < num_elements; i++){
		contig_names[i] = assembly->at(i).name.substr(1);
	}
		 
	ofstream wout(outfile_path);
		wout << "# k: " << kMerSize<< " coverage depth: " << coverage_depth << " seg_min: " << min_seg_len << " gap_len: " << kMerSize<< " count_threshold: " << count_threshold << endl;


	#pragma omp parallel for shared(assembly, cbf, windowSize, outfile_path, kMerSize, min_seg_len, count_threshold) private (idx, repeats, temp, start, end)
	for (idx = 0; idx < num_elements; idx++)
	{	
		CONTIGLIST *contigs = new CONTIGLIST();
		if (assembly->at(idx).data.size() >= kMerSize)
		{
		 contigs->reserve(assembly->at(idx).data.size() - kMerSize + 1);
			for (uint j = 0; j <= assembly->at(idx).data.size() - kMerSize; j++)
			{
				temp = assembly->at(idx).data.substr(j, kMerSize);
				repeats = query(temp, seeds, cbf);
				if (repeats != 0 )
				{
					start = j;
					end = start + kMerSize;
				//	contigs->push_back(ContigRepeatInfo(assembly->at(idx).name.substr(1, assembly->at(idx).name.size()), start, end, repeats));
					contigs->push_back({static_cast<uint32_t>(start), static_cast<uint32_t>(repeats)});
				}
			}

			if (contigs->size() > 0)
			{
				// First filter out the noise in the contig
				noiseFilter(contigs, windowSize);
				// Create Segments in the contig
				//	createSegments(contigs, &wout, kMerSize, min_seg_len, count_threshold);
				createSegments(contigs, &wout, kMerSize, min_seg_len, count_threshold, contig_names[idx], idx);
			}
			
		} 
		delete contigs;

 	} 	

	 wout.close();

	return;

}


