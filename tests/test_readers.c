#include "minunit.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if !defined(_WIN32)
#include <unistd.h>
#endif

#include "CAT_SurfaceIO.h"

/*
 * The surface and annotation readers must turn a malformed file into ERROR.
 * They used to trust the file: a face index past the last vertex was
 * dereferenced by compute_polygon_normals(), and the counts in a header went
 * straight into allocations, so a 44-byte file could ask for gigabytes and a
 * failed allocation was written through as NULL plus a file offset.
 */

/** \brief Write a big-endian int, the byte order of FreeSurfer files. */
static void
put_int(FILE *fp, int v)
{
    unsigned char b[4];

    b[0] = (unsigned char)((unsigned int)v >> 24);
    b[1] = (unsigned char)((unsigned int)v >> 16);
    b[2] = (unsigned char)((unsigned int)v >> 8);
    b[3] = (unsigned char)v;
    fwrite(b, 1, 4, fp);
}

/** \brief Write a big-endian float. */
static void
put_float(FILE *fp, float f)
{
    int v;

    memcpy(&v, &f, sizeof(v));
    put_int(fp, v);
}

/**
 * \brief Write a FreeSurfer triangle surface of a tetrahedron.
 *
 * The header declares n_points and n_faces; n_write_points points and
 * n_write_faces faces are actually written, so a header can promise more
 * than the file holds.  bad_index replaces the last face index if >= 0.
 */
static void
write_fs_surface(const char *file, int n_points, int n_faces,
                 int n_write_points, int n_write_faces, int bad_index)
{
    static const float v[4][3] = {{0, 0, 0}, {10, 0, 0}, {0, 10, 0}, {0, 0, 10}};
    static const int f[4][3] = {{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}};
    unsigned char magic[3] = {0xff, 0xff, 0xfe};
    FILE *fp = fopen(file, "wb");
    int i, j;

    fwrite(magic, 1, 3, fp);
    fputs("created by test_readers\n\n", fp);
    put_int(fp, n_points);
    put_int(fp, n_faces);
    for (i = 0; i < n_write_points; i++)
        for (j = 0; j < 3; j++)
            put_float(fp, v[i % 4][j]);
    for (i = 0; i < n_write_faces; i++)
        for (j = 0; j < 3; j++)
            put_int(fp, (bad_index >= 0 && i == n_write_faces - 1 && j == 2)
                            ? bad_index : f[i % 4][j]);
    fclose(fp);
}

/** \brief Read a surface; returns the reader's status and the point count. */
static Status
read_surface(char *file, int *n_points)
{
    File_formats format;
    int n_objects = 0;
    object_struct **objects = NULL;
    Status status;

    *n_points = -1;
    status = input_graphics_any_format(file, &format, &n_objects, &objects);
    if (status == OK && n_objects == 1)
        *n_points = get_polygons_ptr(objects[0])->n_points;
    if (n_objects > 0)
        delete_object_list(n_objects, objects);
    return status;
}

static void
test_freesurfer_surface(void)
{
    char file[] = "/tmp/test_readers_lh.surf";
    int n;

    write_fs_surface(file, 4, 4, 4, 4, -1);
    MU_ASSERT("a valid FreeSurfer surface is read",
              read_surface(file, &n) == OK && n == 4);

    write_fs_surface(file, 4, 4, 4, 4, 1000000000);
    MU_ASSERT("a face index past the last vertex is an error",
              read_surface(file, &n) == ERROR);

    write_fs_surface(file, -5, -5, 0, 0, -1);
    MU_ASSERT("negative counts are an error", read_surface(file, &n) == ERROR);

    write_fs_surface(file, 1073741824, 1, 0, 0, -1);
    MU_ASSERT("counts the file does not hold are an error",
              read_surface(file, &n) == ERROR);

    write_fs_surface(file, 1, 715827883, 0, 0, -1);
    MU_ASSERT("a face count past INT_MAX / 3 is an error",
              read_surface(file, &n) == ERROR);

    write_fs_surface(file, 4, 4, 4, 2, -1);
    MU_ASSERT("a truncated surface is an error", read_surface(file, &n) == ERROR);

    remove(file);
}

static void
test_off_surface(void)
{
    char file[] = "/tmp/test_readers.off";
    FILE *fp;
    int n;

    fp = fopen(file, "w");
    fputs("OFF\n4 4 0\n0 0 0\n10 0 0\n0 10 0\n0 0 10\n"
          "3 0 2 1\n3 0 1 3\n3 0 3 2\n3 1 2 3\n", fp);
    fclose(fp);
    MU_ASSERT("a valid OFF surface is read", read_surface(file, &n) == OK && n == 4);

    fp = fopen(file, "w");
    fputs("OFF\n4 4 0\n0 0 0\n10 0 0\n0 10 0\n0 0 10\n"
          "3 0 2 1\n3 0 1 3\n3 0 3 2\n3 1 2 999\n", fp);
    fclose(fp);
    MU_ASSERT("a face index past the last vertex is an error in OFF too",
              read_surface(file, &n) == ERROR);

    remove(file);
}

/** \brief Write an annot: n_vertices pairs, then the given colour-table head. */
static void
write_annot(const char *file, int n_vertices, int n_written, int table_count)
{
    FILE *fp = fopen(file, "wb");
    int i;

    put_int(fp, n_vertices);
    for (i = 0; i < n_written; i++)
    {
        put_int(fp, i);
        put_int(fp, 0x0a0b0c);
    }
    if (table_count != 0)
    {
        put_int(fp, 1);             /* tag: a colour table follows */
        put_int(fp, table_count);   /* old layout: number of entries */
        put_int(fp, 2);
        fwrite("x", 1, 2, fp);      /* table name with its NUL */
    }
    fclose(fp);
}

static void
test_annotation(void)
{
    char file[] = "/tmp/test_readers.annot";
    FILE *fp;
    int n_array, n_labels, *array = NULL;
    ATABLE *atable = NULL;

    fp = fopen(file, "wb");
    put_int(fp, 3);
    put_int(fp, 0);
    put_int(fp, 0x0a0b0c);
    put_int(fp, 1);
    put_int(fp, 0x0a0b0c);
    put_int(fp, 2);
    put_int(fp, 0x0a0b0c);
    put_int(fp, 1);                 /* tag: a colour table follows */
    fclose(fp);
    MU_ASSERT("a colour-table tag without a count is an error",
              read_annotation_table(file, &n_array, &array, &n_labels, &atable) == ERROR &&
              array == NULL);

    write_annot(file, -1, 0, 0);
    MU_ASSERT("a negative vertex count is an error",
              read_annotation_table(file, &n_array, &array, &n_labels, &atable) == ERROR);

    write_annot(file, 100000000, 3, 0);
    MU_ASSERT("a vertex count the file does not hold is an error",
              read_annotation_table(file, &n_array, &array, &n_labels, &atable) == ERROR);

    write_annot(file, 3, 3, 2147483647);
    MU_ASSERT("a colour table the file does not hold is an error",
              read_annotation_table(file, &n_array, &array, &n_labels, &atable) == ERROR);

    n_labels = -7;
    atable = (ATABLE *)1;
    write_annot(file, 3, 3, 0);
    MU_ASSERT("codes without a colour table are read",
              read_annotation_table(file, &n_array, &array, &n_labels, &atable) == OK &&
              n_array == 3 && array[2] == 0x0a0b0c);
    MU_ASSERT("and report an empty colour table", n_labels == 0 && atable == NULL);

    free(array);
    remove(file);
}

/** \brief Write a FreeSurfer curvature file that declares n_values and holds n_write. */
static void
write_curv(const char *file, int n_values, int n_write)
{
    unsigned char magic[3] = {0xff, 0xff, 0xff};
    FILE *fp = fopen(file, "wb");
    int i;

    fwrite(magic, 1, 3, fp);
    put_int(fp, n_values);
    put_int(fp, 0);
    put_int(fp, 1);
    for (i = 0; i < n_write; i++)
        put_float(fp, (float)(i + 1));
    fclose(fp);
}

static void
test_freesurfer_curv(void)
{
    const char *file = "test_readers_curv.thickness";
    double *values = NULL;
    int n = -7;

    write_curv(file, 100, 100);
    MU_ASSERT("a complete curvature file is read",
              input_values_any_format((char *)file, &n, &values) == OK &&
              n == 100 && values[0] == 1.0 && values[99] == 100.0);
    free(values);

    values = NULL;
    write_curv(file, 100, 40);
    MU_ASSERT("fewer values than declared are an error, not zeros",
              input_values_any_format((char *)file, &n, &values) == ERROR);
    MU_ASSERT("... and nothing is returned", n == 0 && values == NULL);
    write_curv(file, -3, 40);
    MU_ASSERT("a negative count is an error",
              input_values_any_format((char *)file, &n, &values) == ERROR && n == 0);
    write_curv(file, 2147483647, 40);
    MU_ASSERT("a count the file cannot hold is an error",
              input_values_any_format((char *)file, &n, &values) == ERROR && n == 0);
    remove(file);
}

/** \brief A new tetrahedron mesh; n_faces 0 leaves it without faces. */
static object_struct *
new_tetrahedron(int n_faces)
{
    static const float v[4][3] = {{0, 0, 0}, {10, 0, 0}, {0, 10, 0}, {0, 0, 10}};
    static const int f[4][3] = {{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}};
    object_struct *object = create_object(POLYGONS);
    polygons_struct *p = get_polygons_ptr(object);
    int i, j;

    initialize_polygons(p, WHITE, NULL);
    p->n_points = 4;
    p->n_items = n_faces;
    ALLOC(p->points, 4);
    ALLOC(p->normals, 4);
    ALLOC(p->end_indices, 4);
    ALLOC(p->indices, 12);
    for (i = 0; i < 4; i++)
    {
        fill_Point(p->points[i], v[i][0], v[i][1], v[i][2]);
        fill_Vector(p->normals[i], 0.0, 0.0, 1.0);
        p->end_indices[i] = 3 * (i + 1);
        for (j = 0; j < 3; j++)
            p->indices[3 * i + j] = f[i][j];
    }
    return object;
}

/**
 * \brief A mesh GIFTI does not allow is refused once the .dat file is closed.
 *
 * The .dat file was closed a second time on that path.
 */
static void
test_gifti_external_data(void)
{
    object_struct *object = new_tetrahedron(4);

    MU_ASSERT("a mesh is written with external data",
              output_graphics_any_format("test_readers_ext.dat", ASCII_FORMAT, 1,
                                         &object, NULL) == OK);
    delete_object(object);
    object = new_tetrahedron(0);
    MU_ASSERT("a mesh without faces is an error",
              output_graphics_any_format("test_readers_ext.dat", ASCII_FORMAT, 1,
                                         &object, NULL) != OK);
    get_polygons_ptr(object)->n_items = 4; /* or its arrays are not released */
    delete_object(object);
    remove("test_readers_ext.dat");
    remove("test_readers_ext.gii");
}

/** \brief The writers return an error if the disk is full. */
static void
test_full_disk(void)
{
#if !defined(_WIN32)
    static const char *const surfaces[] = {"test_readers_full.off", "test_readers_full"};
    static const char *const values[] = {"test_readers_full.txt", "test_readers_full"};
    const char *annot = "test_readers_full.annot";
    object_struct *object;
    double v[4] = {1, 2, 3, 4};
    int label[4] = {1, 1, 1, 1}, i;

    /* Linux has a device that is always full; macOS has none */
    if (access("/dev/full", W_OK) != 0)
    {
        printf("  no /dev/full, skipped\n");
        return;
    }
    object = new_tetrahedron(4);
    for (i = 0; i < 2; i++)
    {
        remove(surfaces[i]);
        MU_ASSERT("link to the full device", symlink("/dev/full", surfaces[i]) == 0);
        MU_ASSERT("a surface that does not fit is an error",
                  output_graphics_any_format((char *)surfaces[i], ASCII_FORMAT, 1,
                                             &object, NULL) == ERROR);
        remove(surfaces[i]);
        remove(values[i]);
        MU_ASSERT("link to the full device", symlink("/dev/full", values[i]) == 0);
        MU_ASSERT("values that do not fit are an error",
                  output_values_any_format(values[i], 4, v, TYPE_DOUBLE) == ERROR);
        remove(values[i]);
    }
    remove(annot);
    MU_ASSERT("link to the full device", symlink("/dev/full", annot) == 0);
    MU_ASSERT("an annotation that does not fit is an error",
              write_annotation_table((char *)annot, 4, label, 0, NULL) == ERROR);
    remove(annot);
    delete_object(object);
#endif
}

int main(void)
{
    MU_RUN_TEST(test_freesurfer_surface);
    MU_RUN_TEST(test_off_surface);
    MU_RUN_TEST(test_annotation);
    MU_RUN_TEST(test_freesurfer_curv);
    MU_RUN_TEST(test_gifti_external_data);
    MU_RUN_TEST(test_full_disk);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
