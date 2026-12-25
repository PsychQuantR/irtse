posix_local_path_pattern <- function() {
  roots <- c("Users", "home", "tmp", "var", "private", "opt", "Volumes",
             "srv", "etc", "mnt", "usr", "root")
  paste0("(^|[^A-Za-z0-9._/:-])", "/(", paste(roots, collapse = "|"), ")(/|$)")
}

# This scan is a heuristic aid, not a proof that local paths are absent.
# For first folders with spaces it misses names beginning with anything other
# than a letter or digit, and paths whose spaces are tabs or non-ASCII spaces.
# It also misses paths broken across lines and relative paths, and, in the branch
# for folders with spaces, a path that directly follows "<": that branch does not
# start at "</", so that a closing HTML tag followed by text and another closing
# tag (as in the help index of an installed package) is not taken for a path.
# Two divisions with a space before each slash and none after are taken for a
# path (a false alarm); respacing the expression avoids it.
# A path whose first folder is not one of the twelve roots listed above and
# whose second component begins with a space is not found; with a listed root
# the first pattern finds it. Forms that occur in public packages and are not
# found (the test "Path forms that the scan does not find" runs each through
# the patterns): a file URL (file: and three slashes), a path written directly
# after a compiler flag (-I or -L), an entry of a search path that follows a
# colon after a name of two or more letters (bin: followed by the next path;
# after a single letter the drive pattern finds it), a path in the home folder
# written with a
# tilde and a single file name (~ and the name), and one written with a tilde
# and a user name.
additional_local_path_patterns <- function() {
  c(posix_local_path_pattern(),
    "(^|[^A-Za-z0-9._/:-])/[A-Za-z0-9._~-]+/[A-Za-z0-9._~/-]+",
    "(^|[^A-Za-z0-9._/:<-])/[A-Za-z0-9][^/\n]* [^/\n]*/[^[:space:]]",
    paste0("(^|[^A-Za-z])[A-Za-z]", ":", "/"))
}

# `paths` with the leading `root` removed. A path that is not below `root` is
# returned as it is.
relative_to_root <- function(paths, root) {
  prefix <- paste0(sub("/+$", "", root), "/")
  below <- startsWith(paths, prefix)
  paths[below] <- substring(paths[below], nchar(prefix) + 1L)
  paths
}

# Installed lazy-load databases and RDS files are compressed, and can match
# a short path pattern by chance. Source files are scanned regardless of suffix.
# The default preserves installed-package callers; source scans opt in explicitly.
# With `root`, what belongs to version control is decided from the path below
# that root, so that the name of a folder above the tree does not count: the
# files in a folder named .git and the .git file of a submodule or linked
# worktree at the root itself. A .git file in a folder below the root is read,
# because R CMD build puts it into the package.
# testthat writes tests/testthat/testthat-problems.rds and the folder
# tests/testthat/_problems after a failing run. They hold the output of the
# failures, which can name paths of the machine the tests ran on, and the next
# run would report them; .Rbuildignore keeps them out of the built package.
# In a source tree (`installed = FALSE`) the two at the root of that tree are
# skipped, so `root` is required for it; a file of the same name in a folder
# that ships (inst/tests/testthat, say) is read. In an installed package
# (`installed = TRUE`) neither is dropped because of its name: the files below
# tests/testthat/_problems are read, including those that a package installed
# with its tests from its source folder carries from a failing run, and
# testthat-problems.rds is not read only because no .rds file of an installed
# package is.
scannable_files <- function(paths, installed = TRUE, root = NULL) {
  inside <- if (is.null(root)) paths else relative_to_root(paths, root)
  serialized <- installed & grepl("[.](rdb|rdx|rds)$", inside, ignore.case = TRUE)
  version_control <- inside == ".git" | grepl("(^|/)[.]git/", inside)
  leftover <- !is.null(root) & !installed &
    grepl("^tests/testthat/(testthat-problems[.]rds$|_problems(/|$))", inside)
  paths[!serialized & !version_control & !leftover]
}

# References to the private tracker, written in pieces so that this file does
# not match its own pattern.
private_tracker_pattern <- function() {
  paste0("Psych", "Quant/[^\r\n]*", "#", "[0-9]+")
}

# The patterns of the scan of the shipped package.
shipped_scan_patterns <- function() {
  c(posix_local_path_pattern(), private_tracker_pattern())
}

# The patterns of the scan of the source tree.
source_scan_patterns <- function() {
  c(paste0("[A-Za-z]", ":", "\\\\"), private_tracker_pattern(),
    paste0("/", "issues", "/", "[0-9]+"), additional_local_path_patterns())
}

# Every file below `root`, hidden files included.
tree_files <- function(root) {
  list.files(root, recursive = TRUE, full.names = TRUE, all.files = TRUE)
}

# Whether `root` is the source folder of a package: it has an R folder and,
# unlike an installed package, which also has one, no file Meta/package.rds,
# which R CMD INSTALL writes into every installed package. A Meta folder
# without that file (devtools writes a vignette index into one in a source
# folder with vignettes; on a case-insensitive file system a folder named
# meta also answers to Meta) does not count. The folder in which R CMD check
# runs the tests has neither an R folder nor that file.
is_source_tree <- function(root) {
  dir.exists(file.path(root, "R")) && !file.exists(file.path(root, "Meta", "package.rds"))
}

# Whether `root` is a source tree unpacked from a package that R CMD build
# made, which writes a Packaged field into DESCRIPTION. Such a tree lacks the
# files that .Rbuildignore names: README.md, man-roxygen and .Rbuildignore.
is_built_tree <- function(root) {
  description <- file.path(root, "DESCRIPTION")
  is_source_tree(root) && file.exists(description) &&
    "Packaged" %in% colnames(read.dcf(description))
}

# Whether the tests run in the source folder of the package: the folder two
# levels up is a source tree that R CMD build did not make, as opposed to an
# installed package, also one installed with its tests, or the folder of R CMD
# check. A document that the source folder should have is then required, not
# skipped.
in_source_folder <- function(root = testthat::test_path("..", "..")) {
  is_source_tree(root) && !is_built_tree(root)
}

# The lines of README.md. Outside the source folder the test that asks for them
# is skipped; inside it a missing file is a failure.
source_readme <- function() {
  if (!in_source_folder()) {
    testthat::skip("README.md is checked only in the source folder of the package")
  }
  path <- testthat::test_path("..", "..", "README.md")
  testthat::expect_true(file.exists(path))
  readLines(path, warn = FALSE)
}

# The exported functions whose help pages carry the template of the numerical
# limits.
template_pages <- c("se_info", "se_boot", "design_cumulants", "delta2", "delta3",
                    "risk_diff", "se_diagnostic", "se_select")

# A help page as text: its source file in a source tree, where a missing file is
# an error, or, elsewhere, the page of the installed package. The pieces of
# the installed page are joined without a separator; a space between them would
# stand between a code span and the comma, semicolon or bracket next to it.
help_page_text <- function(name) {
  root <- testthat::test_path("..", "..")
  if (is_source_tree(root)) {
    return(readLines(file.path(root, "man", paste0(name, ".Rd")), warn = FALSE))
  }
  paste(as.character(tools::Rd_db("irtse")[[paste0(name, ".Rd")]]), collapse = "")
}

# The files read by the scan of the shipped package: every file of the
# installed (or loaded) package at `package_root` and, when `source_root` is a
# source tree (is_source_tree()), the files of its R folder. The two roots
# differ when the tests of a source folder run against an installed package,
# whose files are then selected as those of an installed package.
shipped_scan_files <- function(package_root, source_root) {
  source_r <- file.path(source_root, "R")
  in_source <- is_source_tree(source_root)
  paths <- scannable_files(tree_files(package_root),
                           installed = !(in_source && is_source_tree(package_root)),
                           root = package_root)
  # The plain listing of the R folder has no hidden entry and nothing below a
  # folder, so there is nothing for the selection to remove from it.
  if (in_source) paths <- c(paths, list.files(source_r, full.names = TRUE))
  unique(paths)
}

# The files read by the scan of the source tree at `source_root`. Where there
# is no source tree (is_source_tree()), they are the files of the installed
# package at `package_root`.
source_scan_files <- function(package_root, source_root) {
  if (!is_source_tree(source_root)) {
    return(scannable_files(tree_files(package_root), installed = TRUE,
                           root = package_root))
  }
  top <- c("DESCRIPTION", if (!is_built_tree(source_root)) "README.md", "NEWS.md")
  paths <- c(file.path(source_root, top),
             unlist(lapply(c("R", "man", "tests"), function(dir) {
               tree_files(file.path(source_root, dir))
             }), use.names = FALSE))
  scannable_files(paths, installed = FALSE, root = source_root)
}

# The files among `paths` whose bytes match one of `patterns`.
files_matching <- function(paths, patterns) {
  hit <- vapply(paths, function(path) {
    bytes <- readBin(path, "raw", n = file.info(path)$size)
    any(vapply(patterns, function(pattern) length(grepRaw(pattern, bytes)) > 0L,
               logical(1)))
  }, logical(1))
  unname(paths[hit])
}
