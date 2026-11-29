#ifndef TENSO_PROGRESS_LOG_H
#define TENSO_PROGRESS_LOG_H

// Console output of the Batch Process: the many prints of the solvers
// (std::cout) go to a log file, the console shows only a short progress
// (TensoLog::Console()). With verbose on everything stays on the console.

#include <fstream>
#include <iostream>
#include <string>

namespace TensoLog {

// the buffer of the console, taken before any redirection
inline std::streambuf *&ConsoleBuf() {
  static std::streambuf *Buf = std::cout.rdbuf();
  return Buf;
}

// the stream of the progress messages (always on the console)
inline std::ostream &Console() {
  static std::ostream OS(ConsoleBuf());
  return OS;
}

// while alive, std::cout goes to the log file (appended)
class QuietScope {
  std::ofstream File;
  std::streambuf *OldBuf = nullptr;
  bool Active = false;

public:
  explicit QuietScope(bool Quiet, const std::string &Path = "tenso_log.txt") {
    ConsoleBuf(); // (taken now, before the redirection)
    if (!Quiet)
      return;
    File.open(Path, std::ios::app);
    if (!File.is_open())
      return;
    std::cout.flush();
    OldBuf = std::cout.rdbuf(File.rdbuf());
    Active = true;
  }
  ~QuietScope() {
    if (!Active)
      return;
    std::cout.flush();
    std::cout.rdbuf(OldBuf);
  }
  QuietScope(const QuietScope &) = delete;
  QuietScope &operator=(const QuietScope &) = delete;
};

} // namespace TensoLog

#endif
