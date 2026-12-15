/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include "config.h"

#include <ctype.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_ArgvCheck.h"

#define CAT_HELP_WIDTH   79   /* the help is wrapped to this many columns */
#define CAT_HELP_MAXCOL  26   /* option help starts at most in this column */
#define CAT_NAME_LEN    256

/* The program name as the help shows it: without its directory, without the
   "lt-" of a libtool wrapper and without a Windows ".exe". */
static void
program_name(const char *argv0, char *name, size_t size)
{
    const char *base = (argv0 && argv0[0]) ? argv0 : "CAT";
    const char *p;
    size_t len;

    for (p = base; *p; p++)
        if (*p == '/' || *p == '\\')
            base = p + 1;
    if (strncmp(base, "lt-", 3) == 0 && base[3])
        base += 3;

    len = strlen(base);
    if (len > 4 && base[len - 4] == '.' &&
        tolower((unsigned char)base[len - 3]) == 'e' &&
        tolower((unsigned char)base[len - 2]) == 'x' &&
        tolower((unsigned char)base[len - 1]) == 'e')
        len -= 4;
    if (len >= size)
        len = size - 1;
    memcpy(name, base, len);
    name[len] = '\0';
}

/* Width of the leading white space of a line, a tab advancing to the next
   multiple of 8; *rest is set to the first other character. */
static int
indent_width(const char *line, const char *end, const char **rest)
{
    int w = 0;

    while (line < end && (*line == ' ' || *line == '\t')) {
        w = (*line == '\t') ? (w / 8 + 1) * 8 : w + 1;
        line++;
    }
    *rest = line;
    return w;
}

static int
is_blank(const char *line, const char *end)
{
    for (; line < end; line++)
        if (!isspace((unsigned char)*line))
            return 0;
    return 1;
}

/* Write [s, end) with every "%s" replaced by the program name and "%%" by
   "%", without trailing white space. */
static void
put_substituted(FILE *fp, const char *s, const char *end, const char *name)
{
    while (end > s && isspace((unsigned char)end[-1]))
        end--;
    for (; s < end; s++) {
        if (s[0] == '%' && s + 1 < end && s[1] == 's') {
            fputs(name, fp);
            s++;
        } else if (s[0] == '%' && s + 1 < end && s[1] == '%') {
            fputc('%', fp);
            s++;
        } else {
            fputc(*s, fp);
        }
    }
}

/* Write a description: leading and trailing blank lines and the common
   indentation removed, "%s" replaced by the program name. */
static void
print_description(FILE *fp, const char *text, const char *name)
{
    const char *start, *stop, *line, *eol, *rest;
    int min_indent = -1, w;

    if (!text)
        return;

    /* the range from the first to the last non-blank line */
    start = text;
    for (line = text; *line; line = (*eol ? eol + 1 : eol)) {
        eol = strchr(line, '\n');
        if (!eol)
            eol = line + strlen(line);
        if (!is_blank(line, eol))
            break;
        start = *eol ? eol + 1 : eol;
    }
    if (!*start)
        return;
    stop = start;
    for (line = start; *line; line = (*eol ? eol + 1 : eol)) {
        eol = strchr(line, '\n');
        if (!eol)
            eol = line + strlen(line);
        if (!is_blank(line, eol)) {
            stop = eol;
            w = indent_width(line, eol, &rest);
            if (min_indent < 0 || w < min_indent)
                min_indent = w;
        }
    }

    for (line = start; line < stop; line = eol + 1) {
        eol = strchr(line, '\n');
        if (!eol || eol > stop)
            eol = stop;
        if (!is_blank(line, eol)) {
            w = indent_width(line, eol, &rest);
            fprintf(fp, "%*s", w - min_indent, "");
            put_substituted(fp, rest, eol, name);
        }
        fputc('\n', fp);
        if (eol == stop)
            break;
    }
}

static void
print_synopsis(FILE *fp, const char *name, const char *synopsis)
{
    const char *line = synopsis ? synopsis : "", *eol, *rest;
    int first = 1;

    do {
        eol = strchr(line, '\n');
        if (!eol)
            eol = line + strlen(line);
        if (!is_blank(line, eol) || (first && !*eol)) {
            fputs(first ? "Usage: " : "   or: ", fp);
            fputs(name, fp);
            indent_width(line, eol, &rest);
            if (rest < eol) {
                fputc(' ', fp);
                put_substituted(fp, rest, eol, name);
            }
            fputc('\n', fp);
            first = 0;
        }
        line = *eol ? eol + 1 : eol;
    } while (*line);
}

/* Number of values an option takes, as ParseArgv() reads it. */
static int
option_nargs(const ArgvInfo *opt)
{
    int n = (int)(intptr_t)opt->src;
    return n < 1 ? 1 : n;
}

/* "-key <int> <int>": the option and the values it takes */
static void
option_label(const ArgvInfo *opt, char *buf, size_t size)
{
    const char *meta = NULL;
    size_t len;
    int i, n = 1;

    switch (opt->type) {
    case ARGV_INT:
    case ARGV_LONG:
        meta = "<int>";
        n = option_nargs(opt);
        break;
    case ARGV_FLOAT:
        meta = "<float>";
        n = option_nargs(opt);
        break;
    case ARGV_STRING:
        meta = "<str>";
        n = option_nargs(opt);
        break;
    case ARGV_FUNC:
        meta = "<arg>";
        break;
    case ARGV_GENFUNC:
        meta = "<args>";
        break;
    default:
        break;
    }

    snprintf(buf, size, "  %s", opt->key);
    for (i = 0; meta && i < n; i++) {
        len = strlen(buf);
        snprintf(buf + len, size - len, " %s", meta);
    }
}

/* " [default: ...]" for an option that holds a value, else "" */
static void
option_default(const ArgvInfo *opt, char *buf, size_t size)
{
    size_t len;
    int i, n;

    buf[0] = '\0';
    if (!opt->dst)
        return;
    n = option_nargs(opt);

    switch (opt->type) {
    case ARGV_INT:
    case ARGV_LONG:
    case ARGV_FLOAT:
        snprintf(buf, size, " [default:");
        for (i = 0; i < n; i++) {
            len = strlen(buf);
            if (opt->type == ARGV_INT)
                snprintf(buf + len, size - len, " %d", ((int *)opt->dst)[i]);
            else if (opt->type == ARGV_LONG)
                snprintf(buf + len, size - len, " %ld", ((long *)opt->dst)[i]);
            else
                snprintf(buf + len, size - len, " %g", ((double *)opt->dst)[i]);
        }
        break;
    case ARGV_STRING:
        for (i = 0; i < n; i++)
            if (((char **)opt->dst)[i] == NULL)
                return;
        snprintf(buf, size, " [default:");
        for (i = 0; i < n; i++) {
            const char *s = ((char **)opt->dst)[i];
            len = strlen(buf);
            if (s[0])
                snprintf(buf + len, size - len, " %s", s);
            else
                snprintf(buf + len, size - len, " \"\"");
        }
        break;
    default:
        return;
    }
    len = strlen(buf);
    snprintf(buf + len, size - len, "]");
}

/* Word-wrap [s, end) into the columns col..CAT_HELP_WIDTH, starting at column
   *pos of the current output line. Continuation lines are indented to col. */
static void
wrap_words(FILE *fp, const char *s, const char *end, int col, int *pos)
{
    while (s < end) {
        const char *word;
        int len;

        while (s < end && (*s == ' ' || *s == '\t'))
            s++;
        if (s >= end)
            break;
        word = s;
        while (s < end && *s != ' ' && *s != '\t')
            s++;
        len = (int)(s - word);

        if (*pos > col && *pos + 1 + len > CAT_HELP_WIDTH) {
            fprintf(fp, "\n%*s", col, "");
            *pos = col;
        } else if (*pos > col) {
            fputc(' ', fp);
            (*pos)++;
        }
        fwrite(word, 1, (size_t)len, fp);
        *pos += len;
    }
}

/* Does a help line start a list item: "0 - text", "12: text", "3) text",
   "- text" or "* text"? */
static int
is_list_item(const char *s, const char *end)
{
    const char *p = s;

    if (p < end && (*p == '-' || *p == '*') && p + 1 < end && p[1] == ' ')
        return 1;
    while (p < end && isdigit((unsigned char)*p))
        p++;
    if (p == s)
        return 0;
    while (p < end && *p == ' ')
        p++;
    return p + 1 < end && (*p == '-' || *p == ':' || *p == ')') && p[1] == ' ';
}

/* The help of one option from column col on, the cursor being at pos.
   The line breaks that ParseArgv's layout needed are reflowed into
   paragraphs; a break is kept at a blank line, after a line ending in ':',
   before a list item and before a line indented deeper than the others,
   whose extra indentation is kept. */
static void
print_option_help(FILE *fp, const char *help, const char *dflt, int col, int pos)
{
    const char *line, *eol, *rest, *prev_end = NULL;
    int min_indent = -1, first = 1, prev_blank = 0, w;

    if (!help)
        help = "";
    for (line = strchr(help, '\n'); line; line = strchr(line + 1, '\n')) {
        eol = strchr(line + 1, '\n');
        if (!eol)
            eol = line + 1 + strlen(line + 1);
        if (!is_blank(line + 1, eol)) {
            w = indent_width(line + 1, eol, &rest);
            if (min_indent < 0 || w < min_indent)
                min_indent = w;
        }
    }

    line = help;
    for (;;) {
        int extra = 0, blank;

        eol = strchr(line, '\n');
        if (!eol)
            eol = line + strlen(line);
        w = indent_width(line, eol, &rest);
        blank = is_blank(line, eol);
        while (eol > rest && isspace((unsigned char)eol[-1]))
            eol--;

        if (!first && blank) {
            fputc('\n', fp);
            pos = 0;
        } else if (!first) {
            extra = w - min_indent;
            if (extra < 0)
                extra = 0;
            if (prev_blank || extra > 0 || is_list_item(rest, eol) ||
                (prev_end && prev_end[-1] == ':')) {
                fprintf(fp, "\n%*s", col + extra, "");
                pos = col + extra;
            }
        }
        if (!blank) {
            wrap_words(fp, rest, eol, col + extra, &pos);
            prev_end = eol;
        }
        prev_blank = blank;
        first = 0;

        eol = strchr(line, '\n');
        if (!eol)
            break;
        line = eol + 1;
    }
    if (dflt[0]) {
        /* " [default: ...]" stays on one line */
        int dlen = (int)strlen(dflt + 1);

        if (pos < col) {
            fprintf(fp, "%*s", col - pos, "");
        } else if (pos > col && pos + 1 + dlen > CAT_HELP_WIDTH) {
            fprintf(fp, "\n%*s", col, "");
        } else if (pos > col) {
            fputc(' ', fp);
        }
        fputs(dflt + 1, fp);
    }
    fputc('\n', fp);
}

/* Is arg the generic option "-help" or "-version"? Exact aliases count unless
   the tool has that key itself; otherwise arg counts when ParseArgv() would
   take it as an unambiguous abbreviation of the generic option. */
static int
is_generic_option(const char *arg, const char *generic, const char *alias1,
                  const char *alias2, const ArgvInfo *options)
{
    const ArgvInfo *opt;
    size_t len = strlen(arg);
    int matches = 0;

    if (len < 2 || arg[0] != '-')
        return 0;
    for (opt = options; opt && opt->type != ARGV_END; opt++)
        if (opt->key && strcmp(opt->key, arg) == 0)
            return 0;
    if (strcmp(arg, generic) == 0 || (alias1 && strcmp(arg, alias1) == 0) ||
        (alias2 && strcmp(arg, alias2) == 0))
        return 1;

    if (strncmp(generic, arg, len) != 0)
        return 0;
    for (opt = options; opt && opt->type != ARGV_END; opt++)
        if (opt->key && strncmp(opt->key, arg, len) == 0)
            matches++;
    return matches == 0;
}

/* The full help with options (stdout), or the help without them (stderr). */
static void
print_help(FILE *fp, const char *name, const CAT_Usage *usage, int full)
{
    const ArgvInfo *opt;
    char label[CAT_NAME_LEN], dflt[CAT_NAME_LEN];
    int col = 0, has_options = 0, own_h = 0, len, in_section = 0;

    print_synopsis(fp, name, usage->synopsis);
    if (usage->description && !is_blank(usage->description,
                                         usage->description + strlen(usage->description))) {
        fputc('\n', fp);
        print_description(fp, usage->description, name);
    }

    for (opt = usage->options; opt && opt->type != ARGV_END; opt++) {
        if (opt->key && strcmp(opt->key, "-h") == 0)
            own_h = 1;
        if (!opt->key || opt->type == ARGV_VERINFO)
            continue;
        has_options = 1;
        option_label(opt, label, sizeof(label));
        len = (int)strlen(label);
        if (len + 2 > col)
            col = len + 2;
    }
    if (col < 22)
        col = 22;
    if (col > CAT_HELP_MAXCOL)
        col = CAT_HELP_MAXCOL;

    if (!full) {
        if (has_options)
            fprintf(fp, "\nRun '%s -help' to list all options.\n", name);
        return;
    }

    for (opt = usage->options; opt && opt->type != ARGV_END; opt++) {
        if (opt->type == ARGV_VERINFO)
            continue;
        if (!opt->key) {
            if (opt->type == ARGV_HELP && opt->help) {
                fputc('\n', fp);
                print_description(fp, opt->help, name);
                in_section = 1;
            }
            continue;
        }
        if (!in_section) {
            fputs("\nOptions:\n", fp);
            in_section = 1;
        }
        option_label(opt, label, sizeof(label));
        option_default(opt, dflt, sizeof(dflt));
        len = (int)strlen(label);
        fputs(label, fp);
        if (len + 2 > col) {
            fprintf(fp, "\n%*s", col, "");
            len = col;
        } else {
            fprintf(fp, "%*s", col - len, "");
            len = col;
        }
        print_option_help(fp, opt->help, dflt, col, len);
    }

    fputs("\nGeneral options:\n", fp);
    snprintf(label, sizeof(label), own_h ? "  -help, --help" : "  -h, -help, --help");
    fprintf(fp, "%-*s", col, label);
    if ((int)strlen(label) + 2 > col)
        fprintf(fp, "\n%*s", col, "");
    fputs("Print this help and exit.\n", fp);
    fprintf(fp, "%-*s", col, "  -version");
    fputs("Print the version and exit.\n", fp);
}

static void
print_error_tail(const char *name, const CAT_Usage *usage)
{
    print_synopsis(stderr, name, usage->synopsis);
    fprintf(stderr, "Run '%s -help' for more information.\n", name);
}

/**
 * \brief Handle help, version, options and the argument count of a tool.
 *
 * Exits with the conventions of CAT_ArgvCheck.h when the tool is called
 * without arguments, with -help, -h or --help (anywhere on the command line,
 * unless the tool's own table has that key), with -version or --version, with
 * an option ParseArgv() rejects or does not know, or with fewer than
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
void
cat_parse_args(int *argc, char *argv[], const CAT_Usage *usage,
               int min_args, int max_args)
{
    char name[CAT_NAME_LEN];
    int i, n;

    program_name(argv[0], name, sizeof(name));

    if (*argc < 2) {
        print_help(stderr, name, usage, 0);
        exit(EXIT_FAILURE);
    }

    for (i = 1; i < *argc; i++) {
        if (is_generic_option(argv[i], "-help", "-h", "--help", usage->options)) {
            print_help(stdout, name, usage, 1);
            exit(EXIT_SUCCESS);
        }
    }
    for (i = 1; i < *argc; i++) {
        if (is_generic_option(argv[i], "-version", "--version", NULL, usage->options)) {
            printf("%s (CAT-Surface) %s\n", name, PACKAGE_VERSION);
            exit(EXIT_SUCCESS);
        }
    }

    if (usage->options && ParseArgv(argc, argv, usage->options, 0)) {
        print_error_tail(name, usage);
        exit(EXIT_FAILURE);
    }
    if (cat_check_unknown_options(*argc, argv, name)) {
        print_error_tail(name, usage);
        exit(EXIT_FAILURE);
    }

    n = *argc - 1;
    if (n < min_args || (max_args >= 0 && n > max_args)) {
        if (max_args == min_args)
            cat_usage_error(argv[0], usage, "expected %d argument%s, got %d",
                            min_args, min_args == 1 ? "" : "s", n);
        else if (n < min_args)
            cat_usage_error(argv[0], usage, "expected at least %d argument%s, got %d",
                            min_args, min_args == 1 ? "" : "s", n);
        else
            cat_usage_error(argv[0], usage, "expected at most %d argument%s, got %d",
                            max_args, max_args == 1 ? "" : "s", n);
    }
}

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
void
cat_usage_error(const char *argv0, const CAT_Usage *usage, const char *format, ...)
{
    char name[CAT_NAME_LEN];
    va_list ap;

    program_name(argv0, name, sizeof(name));
    fprintf(stderr, "%s: ", name);
    va_start(ap, format);
    vfprintf(stderr, format, ap);
    va_end(ap);
    fputc('\n', stderr);
    print_error_tail(name, usage);
    exit(EXIT_FAILURE);
}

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
int
cat_check_unknown_options(int argc, char *argv[], const char *executable)
{
    char name[CAT_NAME_LEN];
    int i, n_unknown = 0;

    program_name(executable, name, sizeof(name));

    for (i = 1; i < argc; i++) {
        const char *arg = argv[i];
        char *end;

        if (!arg || arg[0] != '-' || arg[1] == '\0')
            continue; /* a file name, or "-" on its own */

        /* a number is a value even though it starts with a minus sign */
        (void)strtod(arg, &end);
        if (*end == '\0')
            continue;

        fprintf(stderr, "%s: unrecognized option \"%s\"\n", name, arg);
        n_unknown++;
    }

    return n_unknown;
}
