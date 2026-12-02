/*
 * Copyright 2026 Google LLC.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its
 *    contributors may be used to endorse or promote products derived from this
 *    software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */

#include <unistd.h>

#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>  // NOLINT
#include <iostream>
#include <string>
#include <system_error>  // NOLINT(build/c++11)
#include <vector>

#include "deepvariant/gbz_base/gbz_base_c_api.h"
#include "absl/cleanup/cleanup.h"
#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/strings/match.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/str_replace.h"
#include "absl/strings/string_view.h"

// Command-line tool to construct an indexed GBZ-base SQLite database from an
// input GBZ graph file. Both the input graph and the output database may live
// on the local filesystem or on Google Cloud Storage (gs:// URLs); GCS paths
// are staged through a temporary local directory.

ABSL_FLAG(std::string, gbz_path, "",
          "Path to the input GBZ graph file. Supports a local path or a gs:// "
          "URL.");
ABSL_FLAG(std::string, db_path, "",
          "Path to the output SQLite database file. Supports a local path or a "
          "gs:// URL. If omitted, defaults to <gbz_path>.db.");
ABSL_FLAG(bool, overwrite, false,
          "If true, overwrite the output database file if it already exists.");
ABSL_FLAG(std::string, temp_dir, "",
          "Temporary directory for staging GCS files. If empty, uses $TMPDIR "
          "or /tmp.");
ABSL_FLAG(bool, keep_temp_files, false,
          "Keep temporary staging files after completion (useful for "
          "debugging).");

namespace {

bool IsGcsPath(absl::string_view path) {
  return absl::StartsWith(path, "gs://");
}

// Validates that `path` has the form gs://<bucket>/<object> with no trailing
// slash.
bool IsValidGcsObjectPath(absl::string_view path) {
  if (!IsGcsPath(path) || absl::EndsWith(path, "/")) {
    return false;
  }
  absl::string_view rest = path.substr(5);  // Strip "gs://"
  size_t slash = rest.find('/');
  return slash != absl::string_view::npos && slash > 0 &&
         slash + 1 < rest.size();
}

// Wraps `arg` in single quotes for POSIX sh, escaping embedded single quotes.
std::string ShellQuote(absl::string_view arg) {
  return absl::StrCat("'", absl::StrReplaceAll(arg, {{"'", "'\\''"}}), "'");
}

bool GcloudStorageCopy(absl::string_view src, absl::string_view dst,
                       bool no_clobber = false) {
  std::string cmd = absl::StrCat("gcloud storage cp ",
                                 no_clobber ? "--no-clobber -- " : "-- ",
                                 ShellQuote(src), " ", ShellQuote(dst));
  std::cout << "Executing: " << cmd << "\n";
  if (std::system(cmd.c_str()) != 0) {
    std::cerr << "gcloud storage copy failed: " << cmd << "\n";
    return false;
  }
  return true;
}

// Advisory probe via `gcloud storage ls`. A non-zero exit status indicates
// either that the object does not exist or that existence could not be
// determined (e.g., transient error or missing credentials); both are reported
// as false so transient probe failures do not block a valid write before
// upload.
bool GcsObjectExists(absl::string_view path) {
  std::string cmd = absl::StrCat("gcloud storage ls -- ", ShellQuote(path),
                                 " > /dev/null 2>&1");
  return std::system(cmd.c_str()) == 0;
}

// Resolves the base directory for temporary files (--temp_dir, $TMPDIR, /tmp).
// Falls back to /var/tmp when /tmp has less than 20 GiB available (e.g., on
// Linux hosts where /tmp is a small RAM-backed tmpfs).
std::string GetBaseTempDir() {
  if (std::string flag_dir = absl::GetFlag(FLAGS_temp_dir); !flag_dir.empty()) {
    return flag_dir;
  }
  if (const char* env_dir = std::getenv("TMPDIR");
      env_dir != nullptr && env_dir[0] != '\0') {
    return env_dir;
  }
  constexpr uintmax_t kMinFreeBytes = uintmax_t{20} << 30;  // 20 GiB
  std::error_code tmp_ec, var_ec;
  auto tmp_space = std::filesystem::space("/tmp", tmp_ec);
  if (!tmp_ec && tmp_space.available < kMinFreeBytes) {
    auto var_space = std::filesystem::space("/var/tmp", var_ec);
    if (!var_ec && var_space.available > tmp_space.available) {
      return "/var/tmp";
    }
  }
  return "/tmp";
}

// Creates a unique staging directory under `base_dir` using `mkdtemp`.
std::string CreateUniqueStagingDir(absl::string_view base_dir) {
  std::error_code fs_ec;
  std::filesystem::create_directories(base_dir, fs_ec);
  std::string pattern =
      (std::filesystem::path(base_dir) / "gbz_db_staging_XXXXXX").string();
  if (mkdtemp(pattern.data()) == nullptr) {
    std::cerr << "Failed to create temporary staging directory under "
              << base_dir << ": " << std::generic_category().message(errno)
              << "\n";
    return "";
  }
  return pattern;
}

}  // namespace

int main(int argc, char** argv) {
  absl::SetProgramUsageMessage(
      "Constructs a GBZ-base SQLite database from an input GBZ file.\n"
      "Supports local paths and Google Cloud Storage (gs://) URLs.\n"
      "Usage:\n"
      "  construct_gbz_base_db <input.gbz> [output.db] [--overwrite]\n"
      "  construct_gbz_base_db --gbz_path=<input.gbz> [--db_path=<output.db>] "
      "[--overwrite]");
  std::vector<char*> positional = absl::ParseCommandLine(argc, argv);

  std::string gbz_path = absl::GetFlag(FLAGS_gbz_path);
  std::string db_path = absl::GetFlag(FLAGS_db_path);

  // Allow positional arguments if flags are not specified.
  size_t pos_idx = 1;
  if (gbz_path.empty() && pos_idx < positional.size()) {
    gbz_path = positional[pos_idx++];
  }
  if (db_path.empty() && pos_idx < positional.size()) {
    db_path = positional[pos_idx++];
  }
  if (pos_idx < positional.size()) {
    std::cerr << "Error: unexpected argument: " << positional[pos_idx] << "\n";
    return 1;
  }

  if (gbz_path.empty()) {
    std::cerr << "Error: input GBZ path must be specified.\n\n"
              << "Usage:\n"
              << "  " << argv[0] << " <input.gbz> [output.db] [--overwrite]\n"
              << "  " << argv[0]
              << " --gbz_path=<input.gbz> [--db_path=<output.db>] "
              << "[--overwrite]\n";
    return 1;
  }

  if (db_path.empty()) {
    db_path = absl::StrCat(gbz_path, ".db");
    std::cout << "Output DB path not specified, defaulting to: " << db_path
              << "\n";
  }

  if (gbz_path == db_path) {
    std::cerr << "Error: input GBZ and output DB paths cannot be identical ("
              << gbz_path << ").\n";
    return 1;
  }

  if (absl::EndsWith(gbz_path, "/") || absl::EndsWith(db_path, "/")) {
    std::cerr
        << "Error: input and output paths cannot have a trailing slash.\n";
    return 1;
  }

  const bool is_input_gcs = IsGcsPath(gbz_path);
  const bool is_output_gcs = IsGcsPath(db_path);
  const bool overwrite = absl::GetFlag(FLAGS_overwrite);

  if (is_input_gcs && !IsValidGcsObjectPath(gbz_path)) {
    std::cerr << "Error: invalid GCS input object path: " << gbz_path << "\n";
    return 1;
  }
  if (is_output_gcs && !IsValidGcsObjectPath(db_path)) {
    std::cerr << "Error: invalid GCS output object path: " << db_path << "\n";
    return 1;
  }

  std::error_code fs_ec;
  if (!is_input_gcs && (!std::filesystem::exists(gbz_path, fs_ec) ||
                        std::filesystem::is_directory(gbz_path, fs_ec))) {
    std::cerr << "Error: input GBZ file does not exist or is a directory: "
              << gbz_path << "\n";
    return 1;
  }

  // Validate output target before staging or downloading inputs.
  if (is_output_gcs) {
    if (!overwrite && GcsObjectExists(db_path)) {
      std::cerr << "Error: output database already exists: " << db_path
                << ". Use --overwrite to replace it or specify a different "
                   "output path.\n";
      return 1;
    }
  } else if (std::filesystem::exists(db_path, fs_ec)) {
    if (!is_input_gcs &&
        std::filesystem::equivalent(gbz_path, db_path, fs_ec)) {
      std::cerr << "Error: input GBZ and output DB resolve to the same file ("
                << gbz_path << ").\n";
      return 1;
    }
    if (std::filesystem::is_directory(db_path, fs_ec)) {
      std::cerr << "Error: output path is a directory (" << db_path
                << "). Please specify a database file path.\n";
      return 1;
    }
    if (!overwrite) {
      std::cerr << "Error: output database already exists: " << db_path
                << ". Use --overwrite to replace it or specify a different "
                   "output path.\n";
      return 1;
    }
  }

  // Stage GCS inputs and outputs through a private temporary directory.
  std::string staging_dir;
  if (is_input_gcs || is_output_gcs) {
    staging_dir = CreateUniqueStagingDir(GetBaseTempDir());
    if (staging_dir.empty()) {
      return 1;
    }
  }

  const bool keep_temp = absl::GetFlag(FLAGS_keep_temp_files);
  absl::Cleanup staging_cleanup = [&staging_dir, keep_temp]() {
    if (staging_dir.empty()) {
      return;
    }
    if (keep_temp) {
      std::cout << "Preserving temporary staging directory: " << staging_dir
                << "\n";
      return;
    }
    std::error_code ec;
    std::filesystem::remove_all(staging_dir, ec);
    if (ec) {
      std::cerr << "Warning: failed to remove staging directory " << staging_dir
                << ": " << ec.message() << "\n";
    }
  };

  std::string local_gbz_path = gbz_path;
  if (is_input_gcs) {
    local_gbz_path =
        (std::filesystem::path(staging_dir) / "input.gbz").string();
    std::cout << "Downloading input GBZ from GCS: " << gbz_path << " -> "
              << local_gbz_path << "...\n";
    if (!GcloudStorageCopy(gbz_path, local_gbz_path)) {
      std::cerr << "Error: failed to download input GBZ from GCS!\n";
      return 1;
    }
  }

  std::string local_db_path;
  if (is_output_gcs) {
    local_db_path = (std::filesystem::path(staging_dir) / "output.db").string();
  } else {
    std::filesystem::path out_p(db_path);
    if (out_p.has_parent_path()) {
      std::filesystem::create_directories(out_p.parent_path(), fs_ec);
      if (fs_ec) {
        std::cerr << "Error: failed to create parent directory for " << db_path
                  << ": " << fs_ec.message() << "\n";
        return 1;
      }
    }
    local_db_path = absl::StrCat(db_path, ".tmp.", getpid());
    std::filesystem::remove(local_db_path, fs_ec);
  }

  std::cout << "Constructing GBZ-base SQLite DB: " << local_db_path << " from "
            << local_gbz_path << "...\n"
            << std::flush;
  if (!gbz_base_construct(local_gbz_path.c_str(), local_db_path.c_str())) {
    std::filesystem::path db_dir =
        std::filesystem::path(local_db_path).parent_path();
    if (db_dir.empty()) db_dir = ".";
    std::error_code space_ec;
    auto space_info = std::filesystem::space(db_dir, space_ec);
    std::cerr << "Error: failed to construct GBZ-base database";
    if (!space_ec) {
      std::cerr << " (free space in " << db_dir.string() << ": "
                << (space_info.available >> 20) << " MiB)";
    }
    std::cerr << "!\n";
    if (!is_output_gcs &&
        !std::filesystem::is_directory(local_db_path, fs_ec)) {
      std::filesystem::remove(local_db_path, fs_ec);
    }
    return 1;
  }

  if (is_output_gcs) {
    std::cout << "Uploading constructed DB to GCS: " << local_db_path << " -> "
              << db_path << "...\n";
    // --no-clobber closes the race between the ls probe and the upload. Note
    // gcloud skips (exit 0) rather than failing if the object appeared in
    // between.
    if (!GcloudStorageCopy(local_db_path, db_path,
                           /*no_clobber=*/!overwrite)) {
      std::cerr << "Error: failed to upload output DB to GCS!\n";
      return 1;
    }
  } else {
    std::filesystem::rename(local_db_path, db_path, fs_ec);
    if (fs_ec) {
      std::cerr << "Error: failed to rename temporary DB " << local_db_path
                << " to " << db_path << ": " << fs_ec.message() << "\n";
      std::filesystem::remove(local_db_path, fs_ec);
      return 1;
    }
  }

  std::cout << "Successfully constructed GBZ-base DB: " << db_path << "\n";
  return 0;
}
