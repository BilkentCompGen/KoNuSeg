#include <mergeSegments.hpp>

// One piece of a contig during merging: its position, its rounded copy number,
// and the bp behind each copy number among its members (for a length-weighted median).
struct MergePiece {
	uint start, end;
	float value;
	vector<pair<float, uint>> parts;           // (rounded copy number, bp)
};

// Length-weighted median of the members' copy numbers: the value covering the
// middle base pair. Always a value that actually occurs, never an average.
static float weightedMedian(vector<pair<float, uint>> &parts)
{
	if (parts.empty())
		return 0.0f;
	sort(parts.begin(), parts.end());
	ulong total = 0;
	for (const auto &p : parts)
		total += p.second;
	ulong run = 0;
	for (const auto &p : parts) {
		run += p.second;
		if (2 * run >= total)
			return p.first;
	}
	return parts.back().first;
}

// Join neighbouring pieces with the same copy number (gap of at most max_gap bp).
static vector<MergePiece> joinEqual(const vector<MergePiece> &in, uint max_gap)
{
	vector<MergePiece> out;
	out.reserve(in.size());
	for (const auto &p : in) {
		if (!out.empty() && out.back().value == p.value && p.start <= out.back().end + max_gap) {
			out.back().end = max(out.back().end, p.end);
			out.back().parts.insert(out.back().parts.end(), p.parts.begin(), p.parts.end());
		} else {
			out.push_back(p);
		}
	}
	return out;
}

// Absorb pieces shorter than min_len into the adjacent neighbour with the closest
// copy number (ties: the longer neighbour). Neighbours must be within max_gap bp;
// a short piece with no close neighbour is kept as it is.
static vector<MergePiece> absorbShort(const vector<MergePiece> &in, uint min_len, uint max_gap)
{
	size_t n = in.size();
	if (n < 2)
		return in;

	vector<bool> join_next(n - 1, false);       // true: piece i and i+1 end up together
	for (size_t i = 0; i < n; i++) {
		if (in[i].end - in[i].start >= min_len)
			continue;
		bool has_prev = i > 0 && in[i].start <= in[i - 1].end + max_gap;
		bool has_next = i + 1 < n && in[i + 1].start <= in[i].end + max_gap;
		if (!has_prev && !has_next)
			continue;
		bool to_next;
		if (!has_prev) {
			to_next = true;
		} else if (!has_next) {
			to_next = false;
		} else {
			float d_prev = fabs(in[i - 1].value - in[i].value);
			float d_next = fabs(in[i + 1].value - in[i].value);
			if (d_prev != d_next)
				to_next = d_next < d_prev;
			else
				to_next = (in[i + 1].end - in[i + 1].start) > (in[i - 1].end - in[i - 1].start);
		}
		if (to_next)
			join_next[i] = true;
		else
			join_next[i - 1] = true;
	}

	vector<MergePiece> out;
	MergePiece cur = in[0];
	for (size_t i = 1; i < n; i++) {
		if (join_next[i - 1]) {
			cur.end = max(cur.end, in[i].end);
			cur.parts.insert(cur.parts.end(), in[i].parts.begin(), in[i].parts.end());
		} else {
			cur.value = weightedMedian(cur.parts);
			out.push_back(cur);
			cur = in[i];
		}
	}
	cur.value = weightedMedian(cur.parts);
	out.push_back(cur);
	return out;
}

void mergeSegments(string outfile_path, uint k_len, uint min_seg_len, float count_threshold)
{
	ofstream wout(outfile_path + "_merged.bed");
	wout << "#contig\tstart\tend\tcopy_number" << endl;
	uint max_gap = k_len;

	// contigs in assembly order (segTable is filled in parallel, so its order varies)
	sort(segTable->begin(), segTable->end(), [](SEGMENTINFO *a, SEGMENTINFO *b) {
		uint32_t ia = a->empty() ? 0 : a->front().contig_idx;
		uint32_t ib = b->empty() ? 0 : b->front().contig_idx;
		return ia < ib;
	});

	for (SEGMENTINFO *segs : *segTable) {
		if (segs->empty()) {
			delete segs;
			continue;
		}

		vector<MergePiece> pieces;
		pieces.reserve(segs->size());
		for (const auto &s : *segs) {
			if (s.end <= s.start)
				continue;
			float v = roundCount(s.count);
			pieces.push_back({s.start, s.end, v, {{v, s.end - s.start}}});
		}

		pieces = joinEqual(pieces, max_gap);
		for (int round = 0; round < 5; round++) {
			size_t before = pieces.size();
			pieces = joinEqual(absorbShort(pieces, min_seg_len, max_gap), max_gap);
			if (pieces.size() == before)
				break;
		}

		const string &name = contig_names[segs->front().contig_idx];
		for (const auto &p : pieces)
			wout << name << "\t" << p.start << "\t" << p.end << "\t" << p.value << endl;

		delete segs;                            // free this contig's segments right away
	}
	segTable->clear();
	wout.close();
}
