#ifndef SKLIB_SEQUENCE_READER_HPP
#define SKLIB_SEQUENCE_READER_HPP

#include <cerrno>
#include <cstring>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <system_error>

#include <unistd.h>
#include <zlib.h>
#include <kseq++/seqio.hpp>

namespace km
{

// FASTA/FASTQ reader (plain or gzip) that throws std::runtime_error instead of behaving like an empty
// file: on a missing or unreadable input, and on one that is truncated or corrupted.
class SequenceReader
{
public:
    explicit SequenceReader(const std::string& path)
        : m_path(path), m_gz(open(path)), m_stream(m_gz, gzread, gzclose)
    {}
    SequenceReader(const SequenceReader&) = delete;
    SequenceReader& operator=(const SequenceReader&) = delete;

    // Read the next record. Returns false at the end of the input.
    bool next(klibpp::KSeq& record)
    {
        if (m_stream >> record)
            return true;
        int code {Z_OK};
        const char* const message {gzerror(m_gz, &code)};
        if (m_stream.err() || code < 0)
            throw std::runtime_error("Error reading sequence file: " + m_path + ": "
                                     + (code == Z_ERRNO ? std::strerror(errno) : message));
        if (m_stream.tqs())
            throw std::runtime_error("Truncated or malformed FASTQ record in sequence file: " + m_path);
        return false;
    }

    // Throw if `path` cannot be read. Does not open it, so a pipe is left untouched.
    static void check_readable(const std::string& path)
    {
        std::error_code ec;
        if (std::filesystem::is_directory(path, ec))
            fail(path, EISDIR);
        if (::access(path.c_str(), R_OK) != 0)
            fail(path, errno);
    }

private:
    [[noreturn]] static void fail(const std::string& path, int error)
    {
        throw std::runtime_error("Error opening sequence file: " + path + ": " + std::strerror(error));
    }

    static gzFile open(const std::string& path)
    {
        check_readable(path);
        errno = 0;
        gzFile gz {gzopen(path.c_str(), "r")};
        if (gz == nullptr)
            fail(path, errno ? errno : ENOMEM);
        return gz;
    }

    std::string m_path;
    gzFile m_gz; // owned (closed) by m_stream
    klibpp::KStreamIn<gzFile, int (*)(gzFile, void*, unsigned int)> m_stream;
};

} // namespace km

#endif // SKLIB_SEQUENCE_READER_HPP
