/* Dock launcher for Genomic Uniquity Pipeline.app.

   The executable stays inside the bundle and loads the project virtualenv's
   Python in-process, so macOS keeps one Dock icon and the bundle name.
   The .app must stay in the project folder (the Desktop icon is a shortcut).
*/
#include <CoreFoundation/CoreFoundation.h>
#include <dirent.h>
#include <dlfcn.h>
#include <limits.h>
#include <mach-o/dyld.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef int (*py_bytes_main)(int, char **);

static void fail(const char *message) {
    fprintf(stderr, "Genomic Uniquity Pipeline: %s\n", message);
    CFStringRef body = CFStringCreateWithCString(NULL, message, kCFStringEncodingUTF8);
    if (body) {
        CFUserNotificationDisplayAlert(
            0, kCFUserNotificationStopAlertLevel,
            NULL, NULL, NULL,
            CFSTR("Genomic Uniquity Pipeline"),
            body, NULL, NULL, NULL, NULL);
        CFRelease(body);
    }
    exit(1);
}

static void parent_dir(char *path) {
    char *slash = strrchr(path, '/');
    if (slash == NULL || slash == path) {
        fail("could not find the project folder from the application path");
    }
    *slash = '\0';
}

static void prepend_env(const char *key, const char *head) {
    const char *old = getenv(key);
    size_t bytes = strlen(head) + (old && old[0] ? strlen(old) : 0) + 2;
    char *value = malloc(bytes);
    if (value == NULL) {
        fail("out of memory");
    }
    if (old && old[0]) {
        snprintf(value, bytes, "%s:%s", head, old);
    } else {
        snprintf(value, bytes, "%s", head);
    }
    setenv(key, value, 1);
    free(value);
}

static void find_libpython(const char *python, char *out, size_t out_size) {
    char resolved[PATH_MAX];
    if (realpath(python, resolved) == NULL) {
        fail("could not resolve the project Python");
    }
    parent_dir(resolved); /* bin */
    parent_dir(resolved); /* interpreter prefix */
    char libdir[PATH_MAX];
    snprintf(libdir, sizeof libdir, "%s/lib", resolved);
    DIR *dir = opendir(libdir);
    if (dir == NULL) {
        fail("could not find libpython next to the project Python");
    }
    const struct dirent *entry;
    while ((entry = readdir(dir)) != NULL) {
        const char *name = entry->d_name;
        if (strncmp(name, "libpython3", 10) == 0 && strstr(name, ".dylib") != NULL) {
            snprintf(out, out_size, "%s/%s", libdir, name);
            closedir(dir);
            return;
        }
    }
    closedir(dir);
    fail("could not find libpython next to the project Python");
}

int main(void) {
    char executable[PATH_MAX];
    uint32_t size = sizeof executable;
    if (_NSGetExecutablePath(executable, &size) != 0) {
        fail("could not locate this application");
    }
    char project[PATH_MAX];
    if (realpath(executable, project) == NULL) {
        fail("could not resolve this application");
    }
    /* <project>/Genomic Uniquity Pipeline.app/Contents/MacOS/<name> */
    parent_dir(project);
    parent_dir(project);
    parent_dir(project);
    parent_dir(project);

    char python[PATH_MAX];
    snprintf(python, sizeof python, "%s/.venv/bin/python", project);
    if (access(python, X_OK) != 0) {
        fail("the project virtualenv Python is missing (.venv/bin/python). "
             "Keep this app inside the project folder.");
    }

    const char *home = getenv("HOME");
    if (home == NULL || home[0] == '\0') {
        fail("HOME is not set");
    }
    char mamba_root[PATH_MAX];
    char tools[PATH_MAX];
    char tools_bin[PATH_MAX];
    char tools_lib[PATH_MAX];
    char local_bin[PATH_MAX];
    snprintf(mamba_root, sizeof mamba_root, "%s/micromamba", home);
    snprintf(tools, sizeof tools, "%s/envs/genomic-uniquity-tools", mamba_root);
    snprintf(tools_bin, sizeof tools_bin, "%s/bin", tools);
    snprintf(tools_lib, sizeof tools_lib, "%s/lib", tools);
    snprintf(local_bin, sizeof local_bin, "%s/.local/bin", home);
    setenv("MAMBA_ROOT_PREFIX", mamba_root, 1);
    prepend_env("PATH", local_bin);
    prepend_env("PATH", tools_bin);
    prepend_env("DYLD_LIBRARY_PATH", tools_lib);

    if (chdir(project) != 0) {
        fail("could not open the project folder");
    }
    char source[PATH_MAX];
    snprintf(source, sizeof source, "%s/source/src", project);
    prepend_env("PYTHONPATH", source);

    char library[PATH_MAX];
    find_libpython(python, library, sizeof library);
    void *handle = dlopen(library, RTLD_NOW | RTLD_GLOBAL);
    if (handle == NULL) {
        fail(dlerror());
    }
    py_bytes_main start = (py_bytes_main)dlsym(handle, "Py_BytesMain");
    if (start == NULL) {
        fail("this Python build has no Py_BytesMain");
    }

    char *args[] = {python, "-m", "genomic_uniquity_pipeline.app", NULL};
    return start(3, args);
}
