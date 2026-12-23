#include<konuseg.hpp>

Config* parseCommandLine(int argc, char **argv) {
    Config *config = new Config(); // Starts with all the default values loaded
    
    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        
        // Check for file paths (Required)
        if (arg == "-fq" && i + 1 < argc) config->infile_fastq = argv[++i];
        else if (arg == "-fa" && i + 1 < argc) config->infile_fasta = argv[++i];
        else if (arg == "-o" && i + 1 < argc) config->outfile_bed = argv[++i];
        
        // Check for optional parameters (Overrides defaults if provided)
        else if (arg == "-g" && i + 1 < argc) config->genome_size = stoll(argv[++i]);
        else if (arg == "-k" && i + 1 < argc) config->k_len = stoi(argv[++i]);
		else if (arg == "-s" && i + 1 < argc) config->seed1 = argv[++i];
        else if (arg == "-fpr" && i + 1 < argc) config->fpr = stod(argv[++i]);
        else if (arg == "-w" && i + 1 < argc) config->window_size = stoi(argv[++i]);
        else if (arg == "-minseg" && i + 1 < argc) config->seg_len = stoi(argv[++i]);
        else if (arg == "-c_thresh" && i + 1 < argc) config->count_threshold = stof(argv[++i]);
        else if (arg == "-knum" && i + 1 < argc) config->k_num = stoul(argv[++i]);
        else if (arg == "-anum" && i + 1 < argc) config->a_num = stoul(argv[++i]);
				else if (arg == "-t"    && i + 1 < argc) config->threads = stoi(argv[++i]);
	      else if (arg == "-cov"  && i + 1 < argc) config->coverage = stof(argv[++i]);
    }

    // Force user to give the file paths
    if (config->infile_fastq.empty() || config->infile_fasta.empty() || config->outfile_bed.empty()) {
        cerr << "Error: You must provide -fq (fastq), -fa (fasta), and -o (bed) arguments." << endl;
        delete config;
        return nullptr;
    }

	// Force seed length to match k-mer length
    if (config->seed1.size() != config->k_len) {
        cerr << "Error: Spaced seed length (" << config->seed1.size()
             << ") must match k-mer length -k (" << config->k_len << ")." << endl;
        cerr << "       Please provide a spaced seed of length " << config->k_len
             << " using -s <seed>." << endl;
        delete config;
        return nullptr;
    }

	 // Genome size must be positive
    if (config->genome_size <= 0) {
        cerr << "Error: Genome size -g (" << config->genome_size << ") must be > 0." << endl;
        delete config;
        return nullptr;
    }



    // k-mer length must be positive and smaller than genome size
    if (config->k_len == 0) {
        cerr << "Error: k-mer length -k must be > 0." << endl;
        delete config;
        return nullptr;
    }
    if ((long long)config->k_len >= config->genome_size) {
        cerr << "Error: k-mer length -k (" << config->k_len
             << ") must be smaller than genome size -g (" << config->genome_size << ")." << endl;
        delete config;
        return nullptr;
    }

    // FPR must be between 0 and 1
    if (config->fpr <= 0.0 || config->fpr >= 1.0) {
        cerr << "Error: False positive rate -fpr (" << config->fpr
             << ") must be between 0 and 1 (exclusive)." << endl;
        delete config;
        return nullptr;
    }

    // Window size must be positive
    if (config->window_size == 0) {
        cerr << "Error: Window size -w must be > 0." << endl;
        delete config;
        return nullptr;
    }
    
    // Count threshold must be positive
    if (config->count_threshold <= 0.0f) {
	    cerr << "Error: -c_thresh must be > 0." << endl;
	    delete config;
	    return nullptr;
		}
		 
   // Coverage cannot be negative (0 = estimate it)
    if (config->coverage < 0.0f) {
        cerr << "Error: -cov must be > 0 (or leave it out to estimate the depth)." << endl;
        delete config;
        return nullptr;
    }

    // Minimum segment length must be greater than k-mer length
    if (config->seg_len <= config->k_len) {
        cerr << "Error: Minimum segment length -minseg (" << config->seg_len
             << ") must be greater than k-mer length -k (" << config->k_len << ")." << endl;
        delete config;
        return nullptr;
    }

    return config;
}


void printUsage(const char* programName) {
    cerr << "Usage: " << programName << " -fq <fastq> -fa <fasta> -o <bed> [options]\n"
         << "Required:\n"
         << "  -fq               Path to input FASTQ file\n"
         << "  -fa               Path to input FASTA file\n"
         << "  -o                Path to output BED file\n"
         << "Options (with defaults):\n"
         << "  -g                Genome size (default: 3000000000)\n"
         << "  -s                Seed value (default: 10010111001110100101110011101001)\n"
         << "  -k                K-mer length (default: 32)\n"
         << "  -fpr              False positive rate (default: 0.01)\n"
         << "  -w                Filtering window size (default: 5)\n"
         << "  -minseg           Minimum segment length for the merging (default:500)\n"
         << "  -c_thresh         CPN difference that starts a new segment, can be fractional (default: 0.5)\n"
         << "  -anum             Distinct number of kmers in assembly/reference (default: 1500000000)\n" 
         << "  -knum             Distinct number of kmers in reads (default: 1500000000)\n"
		 		 << "  -t                Number of threads (default: all available)\n"
         << "  -cov              Read k-mer coverage depth (default: estimated from k-mers that occur once in the assembly)\n";
}




int main(int argc, char **argv)
{
	auto start = std::chrono::steady_clock::now();
	auto end = std::chrono::steady_clock::now();
	std::chrono::duration<double> elapsed_seconds;

	// Check if user provided arguments    
    if (argc <= 1) {
        printUsage(argv[0]); 
        return -1;
    }

    cout << "\t\t[i] > Processing command line arguments..." << endl;
    
    Config *config_file = parseCommandLine(argc, argv);
    if (config_file == nullptr) return -1;

	omp_set_num_threads(config_file->threads);
    cout << "\t\t[i] > Using " << config_file->threads << " threads." << endl;

    config_file->printConfig();

	end = std::chrono::steady_clock::now();
	elapsed_seconds = end - start;
	std::cout << "\t\t[i] > Wall-clock elapsed time: " << elapsed_seconds.count() << "s" << endl;
	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	/////////////////////////////////////////////////////////////////Load Assemly//////////////////////////////////////////////////////////
	start = std::chrono::steady_clock::now();
	cout << "\t\t[i] > Loading assembly from: " << config_file->infile_fasta << endl;
	SEQLIST *assembly = loadAssembly(config_file->infile_fasta, config_file->k_len);
	end = std::chrono::steady_clock::now();
	elapsed_seconds = end - start;
	std::cout << "\t\t[i] > Wall-clock elapsed time: " << elapsed_seconds.count() << "s" << endl;
	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	//////////////////////////////////////////////////////////////////Populate Bloom Filter////////////////////////////////////////////////
	start = std::chrono::steady_clock::now();
		cout << "\t\t[i] > Using assembly k-mers from: " << config_file->infile_fasta << endl;
	cout << "\t\t[i] > Populating Seed Bloom Filter..." << endl;
	SBF *sbf = populateBF(assembly, config_file->seed1, config_file->a_num, config_file->fpr, config_file->k_len);
	end = std::chrono::steady_clock::now();
	elapsed_seconds = end - start;
	std::cout << "\t\t[i] > Wall-clock elapsed time: " << elapsed_seconds.count() << "s" << endl;
	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ////////////////////////////////////////////////////////////////Single-copy assembly k-mers////////////////////////////////////////////
	// Only needed to estimate the depth. Done before the reads are loaded, so the
	// assembly counting filter is freed before the read CBF is built.
	if (config_file->coverage <= 0.0f) {
		start = std::chrono::steady_clock::now();
		cout << "\t\t[i] > Marking assembly k-mers that occur once..." << endl;
		// same number of hash functions as the read CBF (same formula as in loadReads)
		size_t cbf_size = static_cast<size_t>((-1) * (config_file->k_num * log(config_file->fpr)) / (log(2) * log(2)));
		unsigned hash_num = static_cast<unsigned>(round(((double)cbf_size / config_file->k_num) * log(2)));
		if (hash_num < 1)
			hash_num = 1;
		markSingleCopy(assembly, config_file->seed1, config_file->k_len, hash_num);
		end = std::chrono::steady_clock::now();
		elapsed_seconds = end - start;
		std::cout << "\t\t[i] > Wall-clock elapsed time: " << elapsed_seconds.count() << "s" << endl;
	}
	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
	////////////////////////////////////////////////////////////////Populate Counting Bloom Filter/////////////////////////////////////////
	start = std::chrono::steady_clock::now();
	cout << "\t\t[i] > Loading reads from: " << config_file->infile_fastq << endl;
	cout << "\t\t[i] > Populating Counting Bloom Filter..." << endl;
	CBF *cbf = loadReads(config_file->infile_fastq, config_file->k_len, assembly, sbf, config_file->k_num, config_file->fpr, config_file->seed1, config_file->k_len);
	end = std::chrono::steady_clock::now();
	elapsed_seconds = end - start;
	std::cout << "\t\t[i] > Wall-clock elapsed time: " << elapsed_seconds.count() << "s" << endl;
    delete sbf;
	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
		////////////////////////////////////////////////////////////////Coverage Depth/////////////////////////////////////////////////////////
	start = std::chrono::steady_clock::now();
	if (config_file->coverage > 0.0f) {
		coverage_depth = config_file->coverage;
		cout << "\t\t[i] > Using coverage depth from -cov: " << coverage_depth << endl;
	} else {
		cout << "\t\t[i] > Estimating coverage depth..." << endl;
		coverage_depth = estimateCoverage(assembly, cbf, config_file->seed1, config_file->k_len, config_file->fpr);
	}
	end = std::chrono::steady_clock::now();
	elapsed_seconds = end - start;
	std::cout << "\t\t[i] > Wall-clock elapsed time: " << elapsed_seconds.count() << "s" << endl;
	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	////////////////////////////////////////////////////////////////Querying Repeats////////////////////////////////////////////////////////
	start = std::chrono::steady_clock::now();
	cout << "\t\t[i] > Querying repeats & creating segments..." << endl;
	checkRepeats(assembly, cbf, config_file->k_len, config_file->seed1, config_file->genome_size, config_file->window_size, config_file->outfile_bed, config_file->seg_len, config_file->count_threshold);
	end = std::chrono::steady_clock::now();
	elapsed_seconds = end - start;
	std::cout << "\t\t[i] > Wall-clock elapsed time: " << elapsed_seconds.count() << "s" << endl;
    delete cbf;
    delete assembly;
	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	///////////////////////////////////////////////////////////////Merging Segments////////////////////////////////////////////////////////	
	start = std::chrono::steady_clock::now();
	cout << "\t\t[i] > Merging segments..." << endl;
	mergeSegments(config_file->outfile_bed, config_file->k_len, config_file->seg_len, config_file->count_threshold);
	end = std::chrono::steady_clock::now();
	elapsed_seconds = end - start;
	std::cout << "\t\t[i] > Wall-clock elapsed time: " << elapsed_seconds.count() << "s" << endl;
	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	delete config_file;
	delete segTable;


	return 0;
}
