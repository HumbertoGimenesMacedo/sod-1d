/*
 * Creation of folders and replacement of files, for sod1d_filesystem.f90:
 * standard Fortran can neither create a folder nor rename a file, and calling
 * the shell would depend on the system.
 */
#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif

#include <errno.h>
#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <direct.h>
#include <windows.h>
#define SOD1D_MKDIR(path) _mkdir(path)
#else
#define SOD1D_MKDIR(path) mkdir(path, 0777)
#endif

/* Whether `path` names an existing folder. */
static int is_folder(const char *path)
{
    struct stat status;
    return stat(path, &status) == 0 && S_ISDIR(status.st_mode);
}

/*
 * Creates the folder `path` and its missing parents, like `mkdir -p`; both '/'
 * and '\' separate the components. An existing folder is not an error.
 * Returns 0 on success, and otherwise the value of errno of the failure
 * (ENAMETOOLONG for paths of 4096 characters or more).
 */
int sod1d_make_folders(const char *path)
{
    char buffer[4096];
    size_t length = strlen(path);
    size_t i;

    if (length == 0 || length >= sizeof(buffer)) {
        return ENAMETOOLONG;
    }
    memcpy(buffer, path, length + 1);

    for (i = 1; i <= length; ++i) {
        char separator = buffer[i];
        if (separator != '/' && separator != '\\' && separator != '\0') {
            continue;
        }
        /* A drive letter such as "C:" is not created. */
        if (i == 2 && buffer[1] == ':') {
            continue;
        }
        buffer[i] = '\0';
        if (SOD1D_MKDIR(buffer) != 0) {
            int error = errno;
            if (!is_folder(buffer)) {
                return error != 0 ? error : EIO;
            }
        }
        buffer[i] = separator;
    }
    return 0;
}

/*
 * Renames the file `source` to `target`, replacing `target` if it exists, in
 * one operation of the system (rename on POSIX systems, MoveFileEx on
 * Windows), so that `target` is either the old file or the complete new one.
 * Returns 0 on success, and otherwise the error number of the system (errno,
 * or the code of GetLastError on Windows).
 */
int sod1d_replace_file(const char *source, const char *target)
{
#ifdef _WIN32
    if (!MoveFileExA(source, target, MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)) {
        DWORD error = GetLastError();
        return error != 0 ? (int)error : EIO;
    }
#else
    if (rename(source, target) != 0) {
        return errno != 0 ? errno : EIO;
    }
#endif
    return 0;
}
