#include <iostream>
#include <string>
#include <memory>
#include <kseq++/seqio.hpp>

#include <io/Kmer.hpp>
#include <io/SequenceReader.hpp>
#include <io/NucleotideRuns.hpp>


#ifndef KMERATOR_H
#define KMERATOR_H

using namespace std;


namespace km
{


template <typename kuint>
class FileKmerator
{
protected:
    const std::string& m_filename;
    KmerManipulator<kuint>& m_manip;
    Kmer<kuint> m_current_kmer;

public:
    FileKmerator(const std::string& filename, KmerManipulator<kuint>& manipulator)
        : m_filename(filename), m_manip(manipulator)
    {};

    struct Iterator
    {
    protected:
        // Construct an iterator without control on the file stream
        Iterator(FileKmerator& kmerator, std::unique_ptr<km::SequenceReader> stream_ptr)
            : m_rator(kmerator), m_manip(kmerator.m_manip), m_ptr(std::move(stream_ptr))
            , m_remaining_kmers(0), m_seq_idx(0)
        {
            ++(*this);
        }
        // Construct a new file stream from the filename
        Iterator(FileKmerator& kmerator)
            : Iterator ( kmerator, std::make_unique<km::SequenceReader>(kmerator.m_filename) )
        {}

        bool init_run()
        {
            while (true)
            {
                const auto run = km::next_nucleotide_run(m_record.seq, m_seq_idx, m_manip.k);
                if (run.begin != run.end)
                {
                    m_manip.init_kmer();
                    m_seq_idx = run.begin;
                    for (; m_seq_idx < run.begin + m_manip.k - 1; ++m_seq_idx)
                        m_manip.add_nucleotide((m_record.seq[m_seq_idx] >> 1) & 0b11U);
                    m_remaining_kmers = run.end - m_seq_idx;
                    return true;
                }
                if (!m_ptr->next(m_record))
                {
                    m_ptr.reset();
                    return false;
                }
                m_seq_idx = 0;
            }
        }

        friend class FileKmerator;

    public:
        // Return kmer by value
        Kmer<kuint> operator*() const
        {
            return m_rator.m_current_kmer;
        }

        Iterator& operator++()
        {
            // File already consumed
            if (m_ptr == nullptr)
                return *this;

            if (m_remaining_kmers == 0 && !init_run())
                return *this;

            // Get the next kmer
            const kuint nucl {(m_record.seq[m_seq_idx] >> 1) & 0b11U};
            m_rator.m_current_kmer = m_manip.add_nucleotide(nucl);

            m_remaining_kmers -= 1;
            m_seq_idx += 1;

            return *this;
        }

        bool operator==(const Iterator& it) const
        {
            return m_rator.m_filename == it.m_rator.m_filename and m_ptr == it.m_ptr;
        }


    private:
        FileKmerator<kuint>& m_rator;
        KmerManipulator<kuint>& m_manip;
        std::unique_ptr<km::SequenceReader> m_ptr;

        klibpp::KSeq m_record;
        uint64_t m_remaining_kmers;
        uint64_t m_seq_idx;
    };
    

    Iterator begin() { return Iterator(*this); }
    Iterator end() { return Iterator(*this, nullptr); }
};



};


#endif
