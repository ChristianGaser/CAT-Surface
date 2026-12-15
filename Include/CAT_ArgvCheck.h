/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#ifndef _CAT_ARGVCHECK_H_
#define _CAT_ARGVCHECK_H_

#include <ParseArgv.h>

/*
 * Command-line conventions shared by every CAT_* tool (those of GNU and of
 * https://clig.dev):
 *
 *   no arguments           usage line, description and a pointer to -help
 *                          on stderr; exit status 1
 *   -help, -h, --help      usage line, description and every option with its
 *                          default on stdout; exit status 0
 *   -version, --version    "NAME (CAT-Surface) VERSION" on stdout; exit 0
 *   an argument error      "NAME: message", the usage line and a pointer to
 *                          -help on stderr; exit status 1
 *
 * NAME is the program name without its directory. A tool describes itself
 * with a CAT_Usage and calls cat_parse_args() first thing in main().
 */

/**
 * \brief What a tool prints about itself.
 *
 * \c synopsis holds the arguments that follow the program name in the usage
 * line, e.g. "[options] surface_file output_file"; a tool with several forms
 * puts each on a line of its own. \c description says what the tool does,
 * with notes and examples; every "%s" in it is replaced by the program name
 * and "%%" by "%", so a former usage string can be used as it is. Its common
 * indentation and its leading and trailing blank lines are removed.
 * \c options is the ParseArgv() table, or NULL for a tool without options.
 */
typedef struct
{
    const char *synopsis;
    const char *description;
    ArgvInfo   *options;
} CAT_Usage;

/**
 * \brief Handle help, version, options and the argument count of a tool.
 *
 * Exits with the conventions above when the tool is called without
 * arguments, with -help, -h or --help (anywhere on the command line, unless
 * the tool's own table has that key), with -version or --version, with an
 * option ParseArgv() rejects or does not know, or with fewer than
 * \p min_args or more than \p max_args positional arguments. Otherwise it
 * returns with the options applied and \p argc / \p argv holding the program
 * name and the positional arguments, as ParseArgv() leaves them.
 *
 * \param argc     (in/out) argument count; on return 1 + positional arguments
 * \param argv     (in/out) argument vector; on return the positional arguments
 * \param usage    (in)     what the tool prints about itself
 * \param min_args (in)     fewest positional arguments the tool accepts
 * \param max_args (in)     most positional arguments, or -1 for no limit
 */
void cat_parse_args(int *argc, char *argv[], const CAT_Usage *usage,
                    int min_args, int max_args);

/**
 * \brief Report an argument error and exit.
 *
 * Writes "NAME: message" (\p format and the arguments that follow it, as for
 * printf()), the usage line and a pointer to -help to stderr, and exits with
 * EXIT_FAILURE. For errors that cat_parse_args() cannot see, such as a
 * missing required option or two options that exclude each other.
 *
 * \param argv0  (in) argv[0] of the tool
 * \param usage  (in) what the tool prints about itself
 * \param format (in) printf() format of the message, without a newline
 */
void cat_usage_error(const char *argv0, const CAT_Usage *usage,
                     const char *format, ...);

/**
 * \brief Report leftover command-line arguments that look like options.
 *
 * ParseArgv() leaves an argument it does not recognize in argv instead of
 * failing, so a mistyped or removed flag is consumed as a file name later and
 * the tool fails with a confusing message about that "file". Call this after
 * ParseArgv() and before the positional arguments are read: it writes one
 * message per offending argument to stderr and returns how many it found, so
 * the caller can print its usage and exit. cat_parse_args() does all of this.
 *
 * A negative number is a value, not an option -- several tools take one
 * positionally, e.g. the -1 index of CAT_SurfSeparatePolygons or the -0.5
 * extent of CAT_SurfCentral2Pial -- and so is a lone "-".
 *
 * \param argc       (in) argument count left by ParseArgv()
 * \param argv       (in) argument vector left by ParseArgv()
 * \param executable (in) name to print the messages under, usually argv[0];
 *                        its directory is left out
 * \return number of arguments that look like options, 0 when there are none
 */
int cat_check_unknown_options(int argc, char *argv[], const char *executable);

#endif
