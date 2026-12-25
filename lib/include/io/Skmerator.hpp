#include <iostream>
#include <string>
#include <memory>
#include <algorithm>
#include <bit>
#include <kseq++/seqio.hpp>

#include <io/Skmer.hpp>


#ifndef SKMERATOR_H
#define SKMERATOR_H



namespace km
{


template <typename kuint>
class FileSkmerator;



// ----------------------- SEQ ITERATOR ---------------------------

// TrackPos (default false): when true, the iterator records the absolute sequence index at which
// each yielded super-k-mer's buffer slot was created and exposes it via yielded_position(). This is
// used by the parallel-construction intra-sequence chunking (ParallelConstruct.hpp) to emit each
// super-k-mer in exactly one chunk. It is **observation only** — gated by `if constexpr (TrackPos)`,
// so the default (false) instantiation used by FileSkmerator / the query path has bit-for-bit
// identical codegen and zero cost (verified: producer digest + construct index sha256 unchanged).
template <typename kuint, bool TrackPos = false>
class SeqSkmerator
{
protected:
    std::string empty_str{};

    SkmerManipulator<kuint>& m_manip;
    std::string& m_seq;
    Skmer<kuint> m_yielded_skmer;

public:

    SeqSkmerator(SkmerManipulator<kuint>& skmer_manipulator, std::string& sequence)
        : m_manip(skmer_manipulator), m_seq(sequence)
    {};

    SeqSkmerator(SkmerManipulator<kuint>& skmer_manipulator)
        : SeqSkmerator(skmer_manipulator, empty_str)
    {};

    SeqSkmerator& operator=(const SeqSkmerator& other)
    {
        m_seq = other.m_seq;
        m_yielded_skmer = other.m_yielded_skmer;

        return *this;
    }

    Skmer<kuint>& current_skmer()
    {
        return m_yielded_skmer;
    }

    struct Iterator
    {

    private:
        using kpair = typename Skmer<kuint>::pair;
        std::string empty_str{};
        // Sequence file related attributes
        SeqSkmerator& m_rator;   // injected-class-name: SeqSkmerator<kuint, TrackPos>
        std::string& m_seq;
        int64_t m_remaining_nucleotides;
        bool m_consumed;
        bool m_isend;

        // Manipulator to compute interleaved along the sequence
        SkmerManipulator<kuint>& m_manip;
        kuint m_current_minimizer;
        // Whether m_current_minimizer holds a real rank yet: false from init_seq() until the
        // sequence's first candidate is ranked, and that candidate always becomes the minimizer.
        // m_current_minimizer's initial ~0 cannot mean "none yet" by itself: phi is a bijection on
        // the 2m-bit minimizer space, so when 2m fills the word (m = 64 at __uint128_t, 128 at
        // kuint256) one canonical m-mer ranks ~0, and a sequence starting with it took the
        // equal-minimizer branch against the empty slot before the sequence.
        bool m_has_minimizer;

        // Buffered unmasked skmers
        uint64_t m_buffer_size;
        // Allocated ring-buffer capacity = next power of two >= m_buffer_size, so the slot index
        // uses a bit-mask (idx & m_buffer_mask) instead of a runtime modulo by m_buffer_size, which
        // clang compiled to a hardware div on the per-base hot path. Output-identical: every access
        // maps a given absolute index to the same slot, and the live window never exceeds
        // m_buffer_size <= capacity, so no two live indices alias.
        uint64_t m_buffer_capacity;
        uint64_t m_buffer_mask;
        // Super-k-mers on the strand of the sequence: prefix = left flank, suffix = right flank. Their
        // canonical strand only matters once yielded, or compared (update_on_equal_mini).
        std::vector<Skmer<kuint> > m_skmer_buffer_array;
        // Cached phi-rank of each buffered candidate's minimizer, computed once per base in operator++.
        // recompute_minimizer reuses it instead of recomputing phi over the whole window: a slot's
        // minimizer bits do not change once the candidate is built (only its prefix/suffix sizes do),
        // so the cache stays valid. Output-identical -- same ranks, fewer phi evaluations.
        // Twice the slots of the super-k-mer ring: when a super-k-mer is yielded, one ring turn after
        // its creation, the ranks of ALL the m-mers it spans are still there (minimizer_repeats).
        std::vector<kuint> m_skmer_minimizer_rank;
        uint64_t m_rank_mask;
        uint64_t m_ptr_current;
        uint64_t m_ptr_min;
        uint64_t m_ptr_last_round;

        // Per-k-mer split queue. A yielded super-k-mer whose minimizer is an
        // RC-palindrome is split into per-k-mer canonical pieces (issue #7 completion):
        // the first is yielded immediately, the rest wait here and are drained by the
        // next operator++ calls. Empty (idx==size) for the normal single-piece yield.
        std::vector<Skmer<kuint> > m_split_pending;
        uint64_t m_split_idx {0};

        // Creation index (m_ptr_current's value) of the currently-yielded super-k-mer, carried unchanged
        // across its drained split pieces. Maintained only when TrackPos.
        int64_t m_yield_pos {-1};

    public:

        bool consumed() const
        {
            return m_isend;
        }

        // Absolute index (in the bound sequence) of the currently-yielded super-k-mer. Only meaningful
        // when TrackPos; used by the chunked parallel producer to assign each super-k-mer to one chunk.
        int64_t yielded_position() const { return m_yield_pos; }

    protected:
        // Construct an iterator without control on the file stream
        Iterator(SeqSkmerator& skmerator, std::string& sequence)
            : m_rator(skmerator), m_seq(sequence), m_remaining_nucleotides(sequence.length())
            , m_consumed(false), m_isend(false)
            , m_manip(skmerator.m_manip), m_current_minimizer(~static_cast<kuint>(0)), m_has_minimizer(false)
            , m_buffer_size(2 * skmerator.m_manip.k - skmerator.m_manip.m)
            , m_buffer_capacity(std::bit_ceil(m_buffer_size))
            , m_buffer_mask(m_buffer_capacity - 1)
            , m_skmer_buffer_array(std::vector<Skmer<kuint> >(m_buffer_capacity))
            , m_skmer_minimizer_rank(std::vector<kuint>(2 * m_buffer_capacity))
            , m_rank_mask(2 * m_buffer_capacity - 1)
            , m_ptr_current(skmerator.m_manip.k - skmerator.m_manip.m)
            , m_ptr_min(0) // minimizer_position
            , m_ptr_last_round(0)
        {
            if (m_remaining_nucleotides < static_cast<int64_t>(m_manip.k))
            {
                m_consumed = true;
                m_isend = true;
                return;
            }

            this->init_seq();
            this->operator++();
        }

        Iterator(SeqSkmerator& skmerator)
            : Iterator(skmerator, empty_str)

        {};

        Iterator& operator=(const Iterator& other)
        {
            m_rator = other.m_rator;
            m_seq = other.m_seq;
            m_remaining_nucleotides = other.m_remaining_nucleotides;
            m_consumed = other.m_consumed;
            m_isend = other.m_isend;
            m_current_minimizer = other.m_current_minimizer;
            m_has_minimizer = other.m_has_minimizer;

            m_buffer_size = other.m_buffer_size;
            m_buffer_capacity = other.m_buffer_capacity;
            m_buffer_mask = other.m_buffer_mask;
            m_skmer_buffer_array = std::vector(other.m_skmer_buffer_array);
            m_skmer_minimizer_rank = std::vector<kuint>(other.m_skmer_minimizer_rank);
            m_rank_mask = other.m_rank_mask;

            m_ptr_current = other.m_ptr_current;
            m_ptr_min = other.m_ptr_min;
            m_ptr_last_round = other.m_ptr_last_round;

            m_split_pending = other.m_split_pending;
            m_split_idx = other.m_split_idx;

            return *this;
        }

        void init_seq()
        {
            // Start every sequence from the same encoder state. The manipulator outlives a sequence:
            // FileSkmerator reuses it record after record, and every ParallelConstruct/ParallelQuery
            // worker reuses its own across work items. Its window still holds the previous
            // sequence's tail in the slots before this sequence's start. Those slots are masked at
            // yield, but add_nucleotide picks each candidate's orientation on the unmasked pair, so
            // for an RC-palindromic minimizer the stale flank decided the orientation, hence the
            // equal-minimizer cuts, hence the super-k-mer boundaries. A record's stream (and the
            // line grouping of `sskm query`) then depended on which record the same manipulator had
            // processed before it, which differs between -t 1 and -t N. Clearing it makes the stream
            // a function of the sequence alone: what a fresh manipulator yields.
            m_manip.init_skmer();

            // Init the first kmer
            for (uint64_t idx{0} ; idx<m_manip.k-1 ; idx++)
            {
                // Nucl encoding. TODO: Move encoding to dedicated classes
                const kuint nucl {static_cast<kuint>((m_seq[idx] >> 1) & 0b11U)};
                m_manip.roll_forward(nucl);
            }

            m_current_minimizer = ~static_cast<kuint>(0);
            m_has_minimizer = false;

            m_ptr_current = m_rator.m_manip.k - 2;
            m_ptr_min = m_rator.m_manip.k - 2;
            m_remaining_nucleotides -= m_manip.k - 1;
        }

        friend class SeqSkmerator;
        friend class FileSkmerator<kuint>;

    public:
        // Re-initialize this iterator in place over its bound sequence (m_seq), reusing the
        // already-allocated skmer buffers instead of reallocating them. FileSkmerator calls this
        // to advance to the next record without reconstructing the per-sequence iterator -- the
        // dominant cost of 1-k-mer-per-record query workloads. The resulting state is identical to
        // a freshly constructed Iterator over the same sequence (buffers cleared to match the
        // value-initialized construction), so the produced super-k-mers are byte-for-byte the same.
        void reset()
        {
            m_remaining_nucleotides = static_cast<int64_t>(m_seq.length());
            m_consumed = false;
            m_isend = false;
            m_current_minimizer = ~static_cast<kuint>(0);
            m_has_minimizer = false;
            m_ptr_current = m_manip.k - m_manip.m;
            m_ptr_min = 0;
            m_ptr_last_round = 0;
            m_split_pending.clear();
            m_split_idx = 0;
            if constexpr (TrackPos)
                m_yield_pos = -1;
            // Buffers keep their capacity (size 2k-m, constant for a given manipulator); clearing
            // them reproduces a fresh value-initialized construction exactly.
            std::fill(m_skmer_buffer_array.begin(), m_skmer_buffer_array.end(), Skmer<kuint>{});
            std::fill(m_skmer_minimizer_rank.begin(), m_skmer_minimizer_rank.end(), kuint{0});

            if (m_remaining_nucleotides < static_cast<int64_t>(m_manip.k))
            {
                m_consumed = true;
                m_isend = true;
                return;
            }
            this->init_seq();
            this->operator++();
        }

        // Return kmer by value
        Skmer<kuint> operator*() const
        {
            // cout << "operator*" << endl;
            return m_rator.m_yielded_skmer;
        }

        // Build the canonical, φ-permuted yield from the (already masked) super-k-mer in
        // m_rator.m_yielded_skmer.
        //
        // Fast path (the common case): when the minimizer occurs once in the super-k-mer span and
        // is not an RC-palindrome, the whole super-k-mer is already each contained k-mer's
        // strand-invariant canonical frame -- emit a single canonicalized+permuted piece.
        //
        // Ambiguous path: when the minimizer is an RC-palindrome (orientation not pinned) or
        // repeats within the span (occurrence not pinned), the occurrence/orientation must be
        // chosen strand-invariantly per k-mer, or a k-mer stored on one strand would be queried on
        // the other (false negative). canonical_pieces() re-derives each k-mer's frame from its own
        // nucleotides (minimal φ-rank; tie -> most central; tie -> smaller full interleaved value)
        // and regroups consecutive same-frame k-mers into compact super-k-mers. Construction and
        // query both reach this, so they stay consistent at any m (this is the v0.4.2 fix that
        // retired the old m>=7 CLI guard).
        //
        void finalize_and_yield()
        {
            auto& sk = m_rator.m_yielded_skmer;
            m_manip.canonicalize(sk);
            emit_canonical(sk, m_manip.minimizer_is_ambiguous(sk));
        }

    private:
        // Internal version for an unmasked forward window with cached ranks.
        void finalize_at(const uint64_t ptr)
        {
            if constexpr (TrackPos)
                m_yield_pos = static_cast<int64_t>(ptr);

            // Raw canonical orientation (RC works on raw layout). A minimizer unchanged by the reverse
            // complement is a palindrome, any other repeats iff its rank does.
            Skmer<kuint>& sk {m_rator.m_yielded_skmer};
            const kpair raw {sk.m_pair};
            m_manip.mask_absent_nucleotides(sk);
            const Skmer<kuint> rc {m_manip.reverse_complement(sk)};
            const bool one_word {2 * m_manip.m <= sizeof(kuint) * 8};  // else truncated ranks may collide
            bool ambiguous {one_word && (m_manip.minimizer(rc) == m_manip.minimizer(sk)
                                         || minimizer_repeats(ptr, sk.m_pref_size, sk.m_suff_size))};
            if (rc.m_pair < sk.m_pair || (rc.m_pair == sk.m_pair && strand_of(raw, ptr) == reverse_c))
                sk = rc;
            if (!one_word) [[unlikely]]
                ambiguous = m_manip.minimizer_is_ambiguous(sk);

            emit_canonical(sk, ambiguous);
        }

        void emit_canonical(Skmer<kuint>& sk, bool ambiguous)
        {
            m_split_pending.clear();
            m_split_idx = 0;
            if (!ambiguous)
            {
                m_manip.permute_minimizer_slot(sk);
                return;
            }

            // Ambiguous minimizer: re-frame per k-mer, strand-invariantly, then regroup.
            m_manip.canonical_pieces(sk, m_split_pending);
            if (m_split_pending.empty()) // defensive: no contained k-mer -> keep whole
            {
                m_manip.permute_minimizer_slot(sk);
                return;
            }
            m_rator.m_yielded_skmer = m_split_pending[0];
            m_split_idx = 1;
        }

        // Whether the minimizer at position `ptr` occurs again, on either strand, among the `left` m-mers
        // before it and the `right` ones after it. The rank is a bijection of the canonical m-mer, so
        // comparing the cached ranks replaces decoding the super-k-mer and rolling over its m-mers.
        bool minimizer_repeats(const uint64_t ptr, const uint64_t left, const uint64_t right) const
        {
            const kuint* ranks {m_skmer_minimizer_rank.data()};
            const kuint rank {ranks[ptr & m_rank_mask]};
            uint64_t count {0};                                    // counts `ptr` itself as well
            for (uint64_t start {ptr - left}, stop {ptr + right + 1}; start != stop; )
            {
                // Contiguous part up to the end of the ring
                const uint64_t slot {start & m_rank_mask};
                const uint64_t len {std::min(stop - start, m_rank_mask + 1 - slot)};
                for (uint64_t i {0}; i < len; i++) count += (ranks[slot + i] == rank);
                start += len;
            }
            return count >= 2;
        }

    public:
        Iterator& operator++()
        {
            // cout << "operator++" << endl;
            // Drain any pending per-k-mer split pieces before advancing.
            if (m_split_idx < m_split_pending.size()) {
                m_rator.m_yielded_skmer = m_split_pending[m_split_idx++];
                return *this;
            }
            if (m_consumed) {
                m_isend = true;
                // debug_print_buffer();
                return *this;
            }

            const uint64_t k {m_manip.k};
            const uint64_t m {m_manip.m};
            // km::SkmerPrettyPrinter<kuint> pp {k, m};

            // w = 1 (m == k): the window holds a single m-mer, the k-mer itself.
            if (k == m)
                return this->yield_whole_kmer();

            // End of the sequence => final yieldings
            if (m_remaining_nucleotides + k - m <= 0)
            {
                // cout << "final yielding" << endl;
                // debug_print_buffer();
                // Yield the stored but not returned skmers while sequence is already over
                do
                {
                    m_ptr_last_round += 1;
                    // cout << "m_ptr_last_round " << (m_ptr_last_round & m_buffer_mask);
                    // cout << " m_ptr_current " << (m_ptr_current & m_buffer_mask) << endl;

                    // Get yielding candidate
                    Skmer<kuint>& skmer {m_skmer_buffer_array[m_ptr_last_round & m_buffer_mask]};

                    // Yield if needed
                    if (skmer.m_pref_size + skmer.m_suff_size >= k - m)
                    {
                        m_rator.m_yielded_skmer = skmer;
                        finalize_at(m_ptr_last_round - m_buffer_capacity); // filled one ring turn ago

                        // Avoid jumping around the final condition of the do-while
                        if ((m_ptr_last_round & m_buffer_mask) == (m_ptr_current & m_buffer_mask))
                            m_consumed = true;

                        return *this;
                    }
                }
                while ((m_ptr_last_round & m_buffer_mask) != (m_ptr_current & m_buffer_mask));

                // debug_print_buffer();
                m_consumed = true;
                m_isend = true;
                return *this;
            }

            bool yield_needed{false};
            // km::SkmerPrettyPrinter<kuint> pp {k, m};
            while (m_remaining_nucleotides + k - m > 0)
            {
                // -- Save the skmer to yield, if any, before its slot is overwritten
                const uint64_t oldest_slot {(m_ptr_current + 1) & m_buffer_mask};
                const Skmer<kuint>& oldest {m_skmer_buffer_array[oldest_slot]};
                const bool yield_oldest {static_cast<uint64_t>(oldest.m_pref_size) + oldest.m_suff_size >= k - m};
                if (yield_oldest)
                    m_rator.m_yielded_skmer = oldest;
                // pp << m_rator.m_yielded_skmer;
                // cout << pp << " " << ((m_ptr_current + 1) & m_buffer_mask);
                // cout << " remaining " << m_remaining_nucleotides << endl;

                // -- On out of context minimizer
                if (m_ptr_current - m_ptr_min >= k - m)
                {
                    this->solve_out_of_context();
                }

                // Get the next candidate skmer
                Skmer<kuint>& candidate {compute_new_candidate_skmer()};

                // Get the minimizer order key (φ-rank, not the raw value), and cache it so an
                // out-of-context recompute can reuse it instead of re-running phi over the window.
                const kuint candidate_minimizer {canonical_rank(candidate.m_pair, m_ptr_current)};
                m_skmer_minimizer_rank[m_ptr_current & m_rank_mask] = candidate_minimizer;

                // -- A new minimizer has been discovered (the sequence's first candidate always is)
                if (!m_has_minimizer || candidate_minimizer < m_current_minimizer) {
                    this->new_minimizer(candidate_minimizer);
                }

                // The candidate minimizer is the same than the previous minimizer
                else if (candidate_minimizer == m_current_minimizer)
                {
                    this->update_on_equal_mini(m_ptr_current);
                }

                // The candidate is not a minimizer regarding the ongoing one.
                else
                {
                    candidate.m_pref_size = static_cast<uint16_t>(m_ptr_current - m_ptr_min - 1);
                }

                // -- Yield if needed
                if (yield_oldest)
                {
                    finalize_at(m_ptr_current - m_buffer_capacity);
                    if ((m_remaining_nucleotides + k - m) == 0) {
                        yield_needed = true;
                        break;
                    }
                    return *this;
                }

            } // End of the while over the sequence

            // Update the last skmers that are not selected to remove their right part.
            for(uint64_t idx{m_ptr_min+1} ; idx<=m_ptr_current ; idx++)
            {
                Skmer<kuint>& unused_skmer = m_skmer_buffer_array[idx & m_buffer_mask];
                unused_skmer.m_pref_size = unused_skmer.m_suff_size = 0;
            }

            m_ptr_last_round = m_ptr_current;
            // Recursive call to return the already computed skmer array
            if (yield_needed)
                return *this;
            else
                return this->operator++();
        }

        // Degenerate window w = k-m+1 = 1 (m == k): every k-mer is its own minimizer, hence its own
        // super-k-mer, with empty flanks. The sliding-window machinery below cannot express it:
        //   * its out-of-context test (m_ptr_current - m_ptr_min >= k - m) fires on every base, and
        //     recompute_minimizer then runs on the EMPTY window [m_ptr_min+1, m_ptr_current]. It reads
        //     the stale rank of the slot about to be overwritten; when the next k-mer's rank equals
        //     it, update_on_equal_mini compares a candidate with itself and sets its left flank to
        //     k-m+pos_diff-cut = -1, which wraps to 65535 in the uint16_t size and indexes the
        //     per-size mask tables out of bounds (`sskm construct -k 5 -m 5` segfaulted);
        //   * a buffer slot means "no k-mer" by pref + suff < k - m, impossible when k - m = 0, so
        //     the zeroed slots ahead of the sequence would be yielded as phantom k-mers.
        // So yield each k-mer directly. Its creation index (TrackPos) is the position of its last
        // base, the slot-write position the window path would use, so the parallel chunk tiling
        // still assigns it to exactly one chunk.
        Iterator& yield_whole_kmer()
        {
            if (m_remaining_nucleotides <= 0) {
                m_consumed = true;
                m_isend = true;
                return *this;
            }
            m_remaining_nucleotides -= 1;
            m_ptr_current += 1;
            const kuint nucl {static_cast<kuint>((m_seq[m_ptr_current] >> 1) & 0b11U)};
            m_rator.m_yielded_skmer = m_manip.roll_forward(nucl);
            m_rator.m_yielded_skmer.m_pref_size = m_rator.m_yielded_skmer.m_suff_size = 0;
            finalize_at(m_ptr_current);
            return *this;
        }

        void solve_out_of_context()
        {
            const uint64_t k {m_manip.k};
            const uint64_t m {m_manip.m};

            // Set the suffix size of the ooc skmer
            m_skmer_buffer_array[m_ptr_min & m_buffer_mask].m_suff_size = static_cast<uint16_t>(k - m);

            this->recompute_minimizer(m_ptr_min + 1, m_ptr_current);
        }

        void new_minimizer(const kuint minimizer)
        {
            const uint64_t k {m_manip.k};
            const uint64_t m {m_manip.m};

            // Limit the size on the right of the previous skmers
            for (uint64_t idx{0} ; idx < (k - m) ; idx++)
            {
                auto const pred_buff_idx {(m_ptr_current - (k - m) + idx) & m_buffer_mask};
                Skmer<kuint>& predecessor {m_skmer_buffer_array[pred_buff_idx]};
                // Mask the nucleotides from the predecessor that are part of this skmer.
                predecessor.m_suff_size = std::min(predecessor.m_suff_size, static_cast<uint16_t>(k - m - idx - 1));
            }

            // 4 - save the new current minimal skmer and minimizer
            m_ptr_min = m_ptr_current;
            m_current_minimizer = minimizer;
            m_has_minimizer = true;
        }


        Skmer<kuint>& compute_new_candidate_skmer()
        {
            const uint64_t k {m_manip.k};
            const uint64_t m {m_manip.m};

            // -- Compute the new candidate skmer
            m_remaining_nucleotides -= 1;
            m_ptr_current += 1;

            // Past the end of the sequence, slide on empty (0b11) nucleotides
            const bool in_sequence {m_remaining_nucleotides >= 0};
            const kuint nucl {in_sequence ? static_cast<kuint>((m_seq[m_ptr_current] >> 1) & 0b11U)
                                          : static_cast<kuint>(0b11U)};
            Skmer<kuint>& skmer {m_skmer_buffer_array[m_ptr_current & m_buffer_mask]};
            skmer.m_pair = m_manip.roll_forward(nucl);

            // The flanks stop at the sequence extremities
            skmer.m_pref_size = static_cast<uint16_t>(k - m - left_missing(m_ptr_current));
            skmer.m_suff_size = static_cast<uint16_t>(in_sequence ? k - m : k - m + m_remaining_nucleotides);

            return skmer;
        }

        // Nucleotides of the 2k-m window ending at `ptr` that fall before the start of the sequence, and
        // after its end.
        uint64_t left_missing(const uint64_t ptr) const
        { return ptr + 1 >= m_buffer_size ? 0 : m_buffer_size - ptr - 1; }
        uint64_t right_missing(const uint64_t ptr) const
        { return ptr < m_seq.length() ? 0 : ptr + 1 - m_seq.length(); }

        // Strand of the canonical (smaller) encoding of the window ending at `ptr`. The minimizer, on
        // top, decides unless it is a palindrome (or does not fit a word).
        orientation_t strand_of(const kpair& forward, const uint64_t ptr) const
        {
            return m_manip.reverse_strand(forward, left_missing(ptr), right_missing(ptr)) < forward ? reverse_c : forward_c;
        }

        kpair on_strand(const kpair& forward, const uint64_t ptr, const orientation_t strand) const
        {
            return strand == forward_c ? forward
                                       : m_manip.reverse_strand(forward, left_missing(ptr), right_missing(ptr));
        }

        // phi-rank of the canonical minimizer of that window
        kuint canonical_rank(const kpair& forward, const uint64_t ptr) const
        {
            const kuint mini {m_manip.minimizer(forward)};
            if (2 * m_manip.m <= sizeof(kuint) * 8) [[likely]]
                return m_manip.phi(std::min(mini, m_manip.reverse_minimizer(mini)));
            return m_manip.phi(m_manip.minimizer(on_strand(forward, ptr, strand_of(forward, ptr))));
        }

        void update_on_equal_mini(uint64_t ptr_equivalent)
        {
            const uint64_t k{m_manip.k};
            const uint64_t m{m_manip.m};

            const uint64_t pos_diff {ptr_equivalent - m_ptr_min};
            Skmer<kuint>& current_skmer {m_skmer_buffer_array[ptr_equivalent & m_buffer_mask]};
            Skmer<kuint>& prev_skmer {m_skmer_buffer_array[m_ptr_min & m_buffer_mask]};

            // The k-mers are compared on the canonical strand of each super-k-mer
            auto const curr_orient {strand_of(current_skmer.m_pair, ptr_equivalent)};
            auto const prev_orient {strand_of(prev_skmer.m_pair, m_ptr_min)};
            const Skmer<kuint> current_canon {on_strand(current_skmer.m_pair, ptr_equivalent, curr_orient)};
            const Skmer<kuint> prev_canon {on_strand(prev_skmer.m_pair, m_ptr_min, prev_orient)};

            // Define the kmers to compare
            uint64_t const start {std::max(pos_diff, k-m-prev_skmer.m_pref_size)};
            uint64_t const stop {prev_skmer.m_suff_size};
            // Init outside of the first kmer (true if all the kmers are from the first skmer)
            uint64_t first_index_in_new_skmer {stop+1};

            // 1 - Scan all the kmer shared between the 2 skmers to decide where is the limit between the 2 skmers
            for (uint64_t i{start} ; i<=stop ; i++)
            {
                uint64_t const prev_skmer_km_pos {prev_orient == forward_c ? i : k - m - i};
                uint64_t const curr_skmer_km_pos {curr_orient == forward_c
                                                        ? i - pos_diff
                                                        : k - m - i + pos_diff
                                                 };

                // Get out of the loop after the changing point is reached
                if (m_manip.kmer_lt_kmer(current_canon, curr_skmer_km_pos, prev_canon, prev_skmer_km_pos))
                {
                    first_index_in_new_skmer = i;
                    break;
                }
            }

            // Invalidates skmers in between the 2 equivalent minimizers
            for (uint64_t idx{m_ptr_min+1} ; idx<ptr_equivalent ; idx++)
            {
                Skmer<kuint>& invalid {m_skmer_buffer_array[idx & m_buffer_mask]};
                invalid.m_pref_size = invalid.m_suff_size = 0;
            }

            // Close the previous skmer
            prev_skmer.m_suff_size = static_cast<uint16_t>(first_index_in_new_skmer - 1);
            current_skmer.m_pref_size = static_cast<uint16_t>(k-m+pos_diff-first_index_in_new_skmer);

            m_ptr_min = ptr_equivalent;
        }

        /** Compute the dominant minimizer in the slice of the buffer. If multiple identical minimizers are present
         * it will initialize all the prefixes and suffixes of skmers needed to reach the last one.
         * @param buff_start First buffer coordinate to analyse (absolute value)
         * @param buff_stop Last buffer coordinate to analyse (absolute value)
         **/
        void recompute_minimizer(uint64_t buff_start, uint64_t buff_stop)
        {
            // 0 - Select first candidate (reuse its cached φ-rank)
            m_current_minimizer = m_skmer_minimizer_rank[buff_start & m_rank_mask];
            m_ptr_min = buff_start;
            uint64_t first_equal_mini {m_ptr_min};
            uint64_t last_equal_mini {m_ptr_min};

            // 1 - Compute the minimizer in the window
            for (uint64_t idx{buff_start+1} ; idx<=buff_stop ; idx++)
            {
                kuint candidate_minimizer = m_skmer_minimizer_rank[idx & m_rank_mask];

                if (candidate_minimizer < m_current_minimizer)
                {
                    m_current_minimizer = candidate_minimizer;
                    first_equal_mini = idx;
                    last_equal_mini = idx;
                }
                else if (candidate_minimizer == m_current_minimizer)
                {
                    last_equal_mini = idx;
                }
            }

            for (uint64_t idx{buff_start} ; idx<=buff_stop ; idx++)
            {
                Skmer<kuint>& candidate = m_skmer_buffer_array[idx & m_buffer_mask];

                // Before the last equivalent minimizer we can detroy the candidate skmers with larger minimizers
                if (idx < first_equal_mini)
                {
                    candidate.m_pref_size = candidate.m_suff_size = 0;
                }
                else if (idx <= last_equal_mini)
                {
                    kuint candidate_minimizer = m_skmer_minimizer_rank[idx & m_rank_mask];

                    if (candidate_minimizer == m_current_minimizer)
                    {
                        if (idx == first_equal_mini)
                        {
                            // First occurrence: it owns every k-mer on its left whose window no longer
                            // contains the out-of-context minimizer, i.e. a left flank of idx - buff_start.
                            candidate.m_pref_size = static_cast<uint16_t>(idx - buff_start);
                            m_ptr_min = idx;
                        }
                        else
                        {
                            // Later occurrence: update_on_equal_mini splits the k-mers shared with the
                            // previous occurrence (m_ptr_min) and sets both sides of the cut. Nothing may
                            // widen the previous occurrence's left flank afterwards: resetting it to
                            // m_ptr_min - buff_start before each split (as this loop used to) undid, from
                            // the 3rd occurrence on, the cut the previous split had just made, so two raw
                            // super-k-mers claimed the same k-mers and they were emitted twice.
                            this->update_on_equal_mini(idx);
                        }
                    }
                }
                // We now only have to update the left part of remaining skmers
                else
                {
                    candidate.m_pref_size = static_cast<uint16_t>(idx - last_equal_mini - 1);
                }
            }
        }


        // Warning: This function suppose that we are comparing iterator over the same sequence.
        bool operator==(const Iterator& it) const
        {
            if (m_isend and it.m_isend)
                return true;
            else if (m_isend != it.m_isend)
                return false;
                
            return m_remaining_nucleotides == it.m_remaining_nucleotides;
        }

        void debug_print_buffer()
        {
            const uint64_t k{m_manip.k};
            const uint64_t m{m_manip.m};
            km::SkmerPrettyPrinter<kuint> pp {k, m};

            for (uint64_t i{0} ; i<m_buffer_capacity ; i++)
            {
                pp << m_skmer_buffer_array[i];
                std::cout << i << ":\t" << m_skmer_buffer_array[i] << "\t" << pp << std::endl;
            }
        }

        // Public helpers for super-k-mers in either orientation.
        void update_skmer_left_size(Skmer<kuint>& sk, orientation_t strand, uint64_t size)
        { (strand == forward_c ? sk.m_pref_size : sk.m_suff_size) = static_cast<uint16_t>(size); }

        void update_skmer_right_size(Skmer<kuint>& sk, orientation_t strand, uint64_t size)
        { (strand == forward_c ? sk.m_suff_size : sk.m_pref_size) = static_cast<uint16_t>(size); }

        uint16_t get_skmer_left_size(const Skmer<kuint>& sk, orientation_t strand) const
        { return strand == forward_c ? sk.m_pref_size : sk.m_suff_size; }

        uint16_t get_skmer_right_size(const Skmer<kuint>& sk, orientation_t strand) const
        { return strand == forward_c ? sk.m_suff_size : sk.m_pref_size; }

    };

    Iterator begin() { return Iterator(*this, m_seq); }
    Iterator end() { return Iterator(*this); }
};


// ----------------------- FILE ITERATOR ---------------------------


template <typename kuint>
class FileSkmerator
{
protected:
    std::string m_filename;
    SkmerManipulator<kuint>& m_manip;

public:
    FileSkmerator(SkmerManipulator<kuint>& manipulator, const std::string& filename)
        : m_filename(std::string{filename}), m_manip(manipulator)
    {};

    FileSkmerator<kuint>& operator=(const FileSkmerator<kuint>& other)
    {
        m_filename = other.m_filename;
        m_manip = other.m_manip;

        return *this;
    }

    struct Iterator
    {

    private:
        // Sequence file related attributes
        FileSkmerator<kuint>& m_rator;
        std::unique_ptr<klibpp::SeqStreamIn> m_ptr;
        klibpp::KSeq m_record;
        // skmer sequence enumerator
        SeqSkmerator<kuint> m_seq_rator;
        typename SeqSkmerator<kuint>::Iterator m_skmer_iterator;

    protected:
        // Construct an iterator without control on the file stream
        Iterator(FileSkmerator<kuint>& skmerator, std::unique_ptr<klibpp::SeqStreamIn> stream_ptr)
            : m_rator(skmerator), m_ptr(std::move(stream_ptr))
            // Bind the per-sequence enumerator to m_record.seq once. kseq reuses that string
            // object across records (only its contents change), so the binding stays valid and we
            // can re-prime the iterator in place per record instead of rebuilding it.
            , m_seq_rator(skmerator.m_manip, m_record.seq), m_skmer_iterator(m_seq_rator.begin())
        {
            if (m_ptr == nullptr)
                return;

            this->init_record();
        }

        // Construct a new file stream from the filename
        Iterator(FileSkmerator<kuint>& skmerator)
            : Iterator ( skmerator, std::make_unique<klibpp::SeqStreamIn>(skmerator.m_filename.c_str()) )
        {}

        void init_record()
        {
            do
            {
                if ((*m_ptr) >> m_record)
                {
                    // If sequence is too short, skip it
                    if (m_record.seq.length() < m_rator.m_manip.k) {
                        continue;
                    }

                    // Re-prime the (already-bound) per-sequence iterator in place over the new
                    // m_record.seq contents -- reuses the skmer buffers, no reallocation.
                    m_skmer_iterator.reset();

                }
                else
                {
                    // No more sequence to read from the file
                    m_ptr = nullptr;
                    return;
                }
            }
            while (m_skmer_iterator.consumed());
        }

        friend class FileSkmerator;

    public:
        // Return kmer by value
        Skmer<kuint> operator*()
        {
            return m_seq_rator.current_skmer();
        }

        Iterator& operator++()
        {
            m_skmer_iterator.operator++();

            // File already consumed
            if (m_ptr == nullptr)
                return *this;

            // Go to next sequence
            if (m_skmer_iterator.consumed())
            {
                this->init_record();

                // reached the end of the file while looking for the next sequence
                if (m_ptr == nullptr)
                    return *this;
            }

            return *this;
        }

        bool operator==(const Iterator& it) const
        {
            return m_rator.m_filename == it.m_rator.m_filename and m_ptr == it.m_ptr;
        }

    };


    Iterator begin() { return Iterator(*this); }
    Iterator end() { return Iterator(*this, nullptr); }
};


}
#endif