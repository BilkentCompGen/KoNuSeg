
#pragma once

#include <iostream>
#include <string>
#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <omp.h>
#include <cmath>
#include <ctime>
#include <boost/algorithm/string.hpp>
#include <boost/container/list.hpp>
#include <boost/container/stable_vector.hpp>
#include <boost/range/algorithm.hpp>
#include <btllib/bloom_filter.hpp>
#include <btllib/counting_bloom_filter.hpp>
#include <btllib/nthash.hpp>
#include <boost/container/stable_vector.hpp>
#include <boost/tokenizer.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/accumulators/statistics/median.hpp>

#include <chrono>
#include <vector>
#include <sstream>
#include <fstream>
#include <algorithm>
#include <iomanip>


using namespace std;


class Config{

    public:
        string infile_fastq;
        string infile_fasta;
        string outfile_bed;
        
        // Default values (used if the user doesn't provide them in the terminal)
        long long genome_size = 3000000000; 
        string seed1 = "10010111001110100101110011101001";
        uint k_len = 32;
        ulong k_num = 1500000000;
        ulong a_num = 1500000000;
        double fpr = 0.01;
        uint window_size = 5;
        uint seg_len = 500;
        //uint count_threshold = 1;
				float count_threshold = 0.5f;  // after
        int threads = omp_get_max_threads();  // default: all available
        float coverage = 0.0f;                // -cov: read depth; 0 = estimate it from the data



        Config()
        {
            return;
        };

        ~Config()
        {
            return;
        };


        void printConfig()
        {
            cout << "\t\t[i]: Config file" << endl;
            cout << "\t\t[i]:" << infile_fastq << endl;
            cout << "\t\t[i]:" << infile_fasta << endl;
            cout << "\t\t[i]:" << outfile_bed << endl;
            cout << "\t\t[i]:" << genome_size << endl;
            cout << "\t\t[i]:" << seed1 << endl;
            cout << "\t\t[i]:" << k_len << endl;
            cout << "\t\t[i]:" << k_num << endl;
            cout << "\t\t[i]:" << a_num << endl;
            cout << "\t\t[i]:" << fpr << endl;
            cout << "\t\t[i]:" << window_size << endl;
            cout << "\t\t[i]:" << seg_len << endl;
            cout << "\t\t[i]:" << count_threshold << endl;
            cout << "\t\t[i]: coverage: " << (coverage > 0.0f ? to_string(coverage) : string("estimate")) << endl;
            cout << "\t\t[i]: //////////////////////" << endl;
        }
};

class Sequence
{

    public:
        string name;
        string data;

        Sequence()
        {
            return;
        };

        Sequence(string n, string d)
        {
            this->name = n;
            this->data = d;
        };

        ~Sequence()
        {
            return;
        };
};

class ContigInfo{
    
    public:
        string contigName;
        uint start, end;

        ContigInfo()
        {
            
        };


        ContigInfo(string n, uint s, uint e)
        {
            this->contigName = n;
            this->start = s;
            this->end = e;
        };

        ~ContigInfo()
        {
            
        };

        
        void print()
        {
            cout << contigName << "= s" << start << "-e" << end << ":" << endl;
        };
};


/*
class ContigRepeatInfo{
    
    public:
        string contigName;
        uint start, end, numRepeats;

        ContigRepeatInfo()
        {
            
        };


        ContigRepeatInfo(string n, uint s, uint e, uint r)
        {
            // cout << "ovlctr" << endl;
            this->contigName = n;
            this->start = s;
            this->end = e;
            this->numRepeats = r;
        };

        ~ContigRepeatInfo()
        {
            
        };

        
        void print()
        {
            cout << contigName << "= s" << start << "-e" << end << ":" << numRepeats << endl;
        };
};

*/


// One k-mer of a contig: its start position and its read count. The end is
// always start + k, and the contig name is stored once per contig (contig_names),
// so memory per k-mer is 8 bytes whatever the length of the contig names.
struct KmerCount {
    uint32_t start;
    uint32_t numRepeats;
};


/*
class SegmentInfo {
    public:
    
        std::string segmentName;
        uint start, end;
        float count;
    
        SegmentInfo(){ return;	};
    
        SegmentInfo(string n, uint s, uint e, float c)
        {
            this->segmentName = n;
            this->start = s;
            this->end = e;
            this->count = c;
            return;
        };
    
};
*/
 
class SegmentInfo {
    public:
        uint32_t contig_idx;                   // index of the contig in the assembly (name in contig_names)
        uint start, end;
        float count;

        SegmentInfo() { return; };

        SegmentInfo(uint32_t c_idx, uint s, uint e, float c)
        {
            this->contig_idx = c_idx;
            this->start = s;
            this->end = e;
            this->count = c;
            return;
        };
};  
	 
	  
    
class WindowInfo {
    
    public:
        float windowDescriptor;

        WindowInfo()
        {
            return;
        };

        WindowInfo(float n)
        {
            this->windowDescriptor = n;
        return;
        };

        ~WindowInfo()
        {
            return;
        };
};





inline float roundCount(float count)
{
    if (count < 0.25f) return 0.0f;     // essentially absent
    if (count < 0.75f) return 0.5f;     // half copy
    return std::round(count);           // normal rounding: 2.5 -> 3, 2.49 -> 2
};


// aliases
typedef boost::container::stable_vector<Sequence> SEQLIST;
typedef boost::container::stable_vector<uint> REPLIST;
typedef btllib::SeedBloomFilter SBF;
typedef btllib::CountingBloomFilter16 CBF;
typedef btllib::CountingBloomFilter8 ACBF;     // assembly k-mer counts (only need 1 vs more than 1)
//typedef boost::container::stable_vector<ContigRepeatInfo> CONTIGLIST;
typedef std::vector<KmerCount> CONTIGLIST;
typedef boost::container::stable_vector<ContigInfo> CONTIGTABLE;
//typedef boost::container::stable_vector<SegmentInfo> SEGMENTINFO;
typedef std::vector<SegmentInfo> SEGMENTINFO;
typedef boost::container::stable_vector<WindowInfo> WINDOWINFO;
typedef boost::container::stable_vector< SEGMENTINFO* > SEGMENTTABLE;




inline ulong k_assembly=0;
inline ulong k_reads=0;
inline float coverage_depth = 1.0f;    // read depth used for every copy number (set once in main)
inline SEGMENTTABLE* segTable = new SEGMENTTABLE();
inline vector<string> contig_names;            // contig names, stored once (index = assembly order)

// 1 bit per assembly k-mer position: set when the k-mer occurs once in the assembly.
// Filled before the reads are loaded, so the assembly counting filter can be freed early.
inline vector<uint64_t> single_copy_bits;
inline vector<uint64_t> single_copy_offset;    // first bit of each contig (a multiple of 64)
