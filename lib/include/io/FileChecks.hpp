#ifndef SKLIB_FILE_CHECKS_HPP
#define SKLIB_FILE_CHECKS_HPP

#include <filesystem>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <system_error>

namespace km
{

/** Throw if `output` is one of `inputs`, whatever the spelling of the paths (relative, symbolic or
 * hard link). Opening the output truncates it, so the input would be lost before it is read.
 * To be called before the output is opened. Devices and pipes are never refused.
 **/
inline void require_output_is_not_input(const std::string& output, std::initializer_list<std::string> inputs)
{
    namespace fs = std::filesystem;
    std::error_code ec;
    if (!fs::is_regular_file(output, ec))
        return;
    for (const std::string& input : inputs)
        if (fs::equivalent(output, input, ec))
            throw std::runtime_error("the output file is also an input, choose another output path: " + output);
}

} // namespace km

#endif // SKLIB_FILE_CHECKS_HPP
