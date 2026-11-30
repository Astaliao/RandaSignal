/**
 * @file    data_loader.c
 * @brief   数据入口实现：流式解析束表 / 点迹 CSV，落盘束表
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：frame_stream.read_beams / _rows、run_real.load_csv、realio._pick（列名别名）、
 *             frame_stream.BeamRecorder。
 *
 * 实现要点：
 *   - 纯 C 标准库（stdio / stdlib / string / ctype），不引第三方 CSV 库；
 *   - 一行一读（fgets），字段原地切分（支持双引号包裹、去首尾空格），整表不进内存；
 *   - 表头只认一次列名（忽略 ASCII 大小写），之后按列下标取值，快且稳；
 *   - 数值解析用 strtod / strtol，解析失败给缺省值（NaN / -1），必填列出错时报行号。
 */
#define _CRT_SECURE_NO_WARNINGS      /* MSVC：fopen 被 _s 版本替代的告警，这里就是要可移植的 fopen */

#include "data_loader.h"

#include <ctype.h>
#include <limits.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

/* ========================= 列名别名（对齐 realio.py / frame_stream.py） ========================= */

/** @brief 圈号列别名 */
static const char *const K_COLS[]   = { "k", "frame", "sweep", "scan", "圈", "圈号", "帧", "圈数", NULL };
/** @brief 束号列别名 */
static const char *const N_COLS[]   = { "n", "beam_no", "beam_idx", "束号", "束", NULL };
/** @brief 时刻列别名 */
static const char *const T_COLS[]   = { "t", "t_s", "time", "time_s", "时间", NULL };
/** @brief 方位列别名 */
static const char *const AZ_COLS[]  = { "az_m", "az", "az_deg", "bearing", "brg", "angle",
                                        "方位", "方位角", "角度", NULL };
/** @brief 距离列别名 */
static const char *const R_COLS[]   = { "r_m", "r", "range", "range_m", "dist", "distance",
                                        "距离", "斜距", NULL };
/** @brief 船长列别名 */
static const char *const LEN_COLS[] = { "len_m", "len", "length", "length_m", "船长", NULL };
/** @brief 船宽列别名（Contact 不用船宽，只透传解析） */
static const char *const BW_COLS[]  = { "beam_m", "beam", "船宽", NULL };
/** @brief 径向段宽列别名（真机三列格式的"宽度"就是它：本束扫到的径向宽度 w） */
static const char *const SW_COLS[]  = { "w_m", "seg_m", "swath_m", "回波宽度", "剖面宽度",
                                        "宽度", "宽度m", "width", NULL };
/** @brief 批号列别名 */
static const char *const OBJ_COLS[] = { "obj_id", "tid", "truth", "truth_id", "id", "trk", "track",
                                        "track_id", "批号", "目标编号", "目标", NULL };
/** @brief 真值目标编号列别名 */
static const char *const TID_COLS[] = { "truth_id", "truth_tid", "gt_id", NULL };
/** @brief 真值 x 列别名 */
static const char *const TX_COLS[]  = { "truth_x", "gt_x", "true_x", NULL };
/** @brief 真值 y 列别名 */
static const char *const TY_COLS[]  = { "truth_y", "gt_y", "true_y", NULL };

/* ========================= 内部小工具 ========================= */

/** @brief CSV 流游标：一行一读、原地切分 */
typedef struct {
    FILE *f;                        /**< 文件句柄 */
    char *line;                     /**< 当前行缓冲（malloc） */
    int   line_no;                  /**< 当前行号（含表头，从 1 起） */
    int   nfield;                   /**< 当前行字段数 */
    char *field[CSV_MAX_FIELD];     /**< 当前行各字段（指向 line 内部） */
} Csv;

/**
 * @brief  写错误信息（printf 风格，截断到缓冲长度）
 * @param[out] err      错误缓冲（可为 NULL）
 * @param[in]  size     缓冲长度
 * @param[in]  fmt      格式串
 * @param[in]  ...      格式参数
 * @return 无
 */
static void set_err(char *err, int size, const char *fmt, ...)
{
    va_list ap;
    if (!err || size <= 0) return;
    va_start(ap, fmt);
    vsnprintf(err, (size_t)size, fmt, ap);
    va_end(ap);
}

/**
 * @brief  字符串是否全空白
 * @param[in] s  字符串
 * @return 1 全空白（含空串）；0 有非空白字符
 */
static int is_blank(const char *s)
{
    for (; *s; ++s)
        if (!isspace((unsigned char)*s)) return 0;
    return 1;
}

/**
 * @brief  去掉字符串首尾空白（原地）
 * @param[in,out] s  字符串
 * @return 处理后的字符串指针
 */
static char *trim(char *s)
{
    char *e;
    while (isspace((unsigned char)*s)) s++;
    e = s + strlen(s);
    while (e > s && isspace((unsigned char)e[-1])) e--;
    *e = '\0';
    return s;
}

/**
 * @brief  把一行按逗号切分成字段（支持 "..." 引号与 "" 转义），原地修改
 * @param[in,out] line   行文本
 * @param[out]    field  字段指针数组
 * @param[in]     max    数组容量
 * @return 字段数
 */
static int csv_split(char *line, char **field, int max)
{
    int n = 0;
    char *p = line, *out = line;
    field[n++] = out;
    int inq = 0;
    while (*p) {
        if (inq) {
            if (*p == '"') {
                if (p[1] == '"') { *out++ = '"'; p += 2; }   /* "" → " */
                else { inq = 0; p++; }
            } else *out++ = *p++;
        } else if (*p == '"') { inq = 1; p++; }
        else if (*p == ',') {
            *out++ = '\0';
            p++;
            if (n >= max) break;
            field[n++] = out;
        } else *out++ = *p++;
    }
    *out = '\0';
    for (int i = 0; i < n; ++i) field[i] = trim(field[i]);
    return n;
}

/**
 * @brief  打开 CSV（二进制读，防 CRLF 被文本模式改写）
 * @param[out] c        游标
 * @param[in]  path     路径
 * @param[out] err      错误缓冲
 * @param[in]  err_size 缓冲长度
 * @return 1 成功；0 失败（err 已填）
 */
static int csv_open(Csv *c, const char *path, char *err, int err_size)
{
    memset(c, 0, sizeof(*c));
    c->line = (char *)malloc(CSV_MAX_LINE);
    c->f = fopen(path, "rb");
    if (!c->f || !c->line) {
        set_err(err, err_size, "打不开文件: %s", path);
        if (c->f) fclose(c->f);
        free(c->line);
        c->f = NULL;
        c->line = NULL;
        return 0;
    }
    return 1;
}

/**
 * @brief  关闭 CSV 并释放行缓冲
 * @param[in,out] c  游标
 * @return 无
 */
static void csv_close(Csv *c)
{
    if (c->f) fclose(c->f);
    free(c->line);
    c->f = NULL;
    c->line = NULL;
}

/**
 * @brief  读下一行并切分；跳过空行，去掉 CR/LF 与文件头 UTF-8 BOM
 * @param[in,out] c  游标
 * @return 1 读到一行；0 文件结束；-1 读错
 */
static int csv_next(Csv *c)
{
    size_t len;
    for (;;) {
        if (!fgets(c->line, CSV_MAX_LINE, c->f)) return feof(c->f) ? 0 : -1;
        c->line_no++;
        len = strlen(c->line);
        if (len == CSV_MAX_LINE - 1 && c->line[len - 1] != '\n' && !feof(c->f)) {
            int ch;                                     /* 行过长：丢弃剩余部分 */
            while ((ch = fgetc(c->f)) != EOF && ch != '\n') {}
        }
        if (len > 0 && c->line[len - 1] == '\n') c->line[--len] = '\0';
        if (len > 0 && c->line[len - 1] == '\r') c->line[--len] = '\0';
        if (c->line_no == 1 && len >= 3 &&
            (unsigned char)c->line[0] == 0xEF && (unsigned char)c->line[1] == 0xBB &&
            (unsigned char)c->line[2] == 0xBF) {
            memmove(c->line, c->line + 3, len - 3 + 1);  /* 去 BOM */
            len -= 3;
        }
        if (is_blank(c->line)) continue;
        c->nfield = csv_split(c->line, c->field, CSV_MAX_FIELD);
        return 1;
    }
}

/**
 * @brief  表头字段小写化（仅 ASCII 字母，中文原样），便于忽略大小写匹配
 * @param[in,out] field  字段数组
 * @param[in]     n      字段数
 * @return 无
 */
static void lower_fields(char **field, int n)
{
    for (int i = 0; i < n; ++i)
        for (char *p = field[i]; *p; ++p)
            if ((unsigned char)*p < 128) *p = (char)tolower((unsigned char)*p);
}

/**
 * @brief  在表头里找第一个命中别名的列
 * @param[in] field    表头字段（已小写）
 * @param[in] n        字段数
 * @param[in] aliases  别名表（NULL 结尾）
 * @return 列下标；-1 没找到
 */
static int find_col(char **field, int n, const char *const *aliases)
{
    for (int a = 0; aliases[a]; ++a)
        for (int i = 0; i < n; ++i)
            if (strcmp(field[i], aliases[a]) == 0) return i;
    return -1;
}

/**
 * @brief  解析浮点字段；空或非数字给缺省值
 * @param[in] s    字段文本（可为 NULL）
 * @param[in] def  缺省值
 * @return 解析值或缺省值
 */
static double parse_d(const char *s, double def)
{
    char *end;
    double v;
    if (!s || !*s) return def;
    v = strtod(s, &end);
    while (isspace((unsigned char)*end)) end++;
    return (end != s && *end == '\0') ? v : def;
}

/**
 * @brief  解析整数字段（允许 "12.0" 这种浮点写法，四舍五入）；空或非数字给缺省值
 * @param[in] s    字段文本（可为 NULL）
 * @param[in] def  缺省值
 * @return 解析值或缺省值
 */
static int parse_i(const char *s, int def)
{
    char *end;
    long v;
    if (!s || !*s) return def;
    v = strtol(s, &end, 10);
    if (end != s && (*end == '.' || *end == 'e' || *end == 'E'))   /* 浮点写法 */
        return (int)floor(parse_d(s, (double)def) + 0.5);
    while (isspace((unsigned char)*end)) end++;
    return (end != s && *end == '\0') ? (int)v : def;
}

/* ========================= 对外接口 ========================= */

/** @copydoc read_beams_csv */
int read_beams_csv(const char *path, BeamRowFn fn, void *user,
                   char *err, int err_size)
{
    Csv c;
    int ik, in, it, iaz, ir, ilen, ibw, isw, iobj, itid, itx, ity;
    int rc, seq = 0;
    BeamRow row;

    if (!csv_open(&c, path, err, err_size)) return -1;
    if (csv_next(&c) != 1) {
        set_err(err, err_size, "空文件或没有表头: %s", path);
        csv_close(&c);
        return -1;
    }
    lower_fields(c.field, c.nfield);
    ik   = find_col(c.field, c.nfield, K_COLS);
    in   = find_col(c.field, c.nfield, N_COLS);
    it   = find_col(c.field, c.nfield, T_COLS);
    iaz  = find_col(c.field, c.nfield, AZ_COLS);
    ir   = find_col(c.field, c.nfield, R_COLS);
    ilen = find_col(c.field, c.nfield, LEN_COLS);
    ibw  = find_col(c.field, c.nfield, BW_COLS);
    isw  = find_col(c.field, c.nfield, SW_COLS);
    iobj = find_col(c.field, c.nfield, OBJ_COLS);
    itid = find_col(c.field, c.nfield, TID_COLS);
    itx  = find_col(c.field, c.nfield, TX_COLS);
    ity  = find_col(c.field, c.nfield, TY_COLS);
    if (iaz < 0 || ir < 0) {
        set_err(err, err_size, "束表缺少必需列: 方位(az)=%d 距离(r)=%d（圈号 k 可选，没有则按方位回绕判圈）",
                iaz, ir);
        csv_close(&c);
        return -1;
    }

    while ((rc = csv_next(&c)) == 1) {
        if (iaz >= c.nfield || ir >= c.nfield || is_blank(c.field[iaz]) || is_blank(c.field[ir]))
            continue;                                      /* 同 Python _rows：az/r 空的行跳过 */
        memset(&row, 0, sizeof(row));
        row.has_k = (ik >= 0);
        row.k     = (ik >= 0 && ik < c.nfield) ? parse_i(c.field[ik], 0) : -1;
        row.n     = (in >= 0 && in < c.nfield) ? parse_i(c.field[in], 0) : seq;
        row.line  = c.line_no;
        row.t     = (it >= 0 && it < c.nfield) ? parse_d(c.field[it], CSV_NAN) : CSV_NAN;
        row.az    = parse_d(c.field[iaz], CSV_NAN);
        row.r     = parse_d(c.field[ir], CSV_NAN);
        row.len_m = (ilen >= 0 && ilen < c.nfield) ? parse_d(c.field[ilen], CSV_NAN) : CSV_NAN;
        row.beam_m= (ibw >= 0 && ibw < c.nfield) ? parse_d(c.field[ibw], CSV_NAN) : CSV_NAN;
        row.w_m   = (isw >= 0 && isw < c.nfield) ? parse_d(c.field[isw], CSV_NAN) : CSV_NAN;
        row.obj   = (iobj >= 0 && iobj < c.nfield) ? parse_i(c.field[iobj], -1) : -1;
        row.truth_id = (itid >= 0 && itid < c.nfield) ? parse_i(c.field[itid], -1) : -1;
        row.truth_x  = (itx >= 0 && itx < c.nfield) ? parse_d(c.field[itx], CSV_NAN) : CSV_NAN;
        row.truth_y  = (ity >= 0 && ity < c.nfield) ? parse_d(c.field[ity], CSV_NAN) : CSV_NAN;
        row.has_truth = row.truth_id >= 0 && !isnan(row.truth_x) && !isnan(row.truth_y);
        seq++;
        if (isnan(row.az) || isnan(row.r)) {
            set_err(err, err_size, "第 %d 行 az/r 不是数字: az='%s' r='%s'",
                    c.line_no, c.field[iaz], c.field[ir]);
            csv_close(&c);
            return -1;
        }
        if (fn) {
            rc = fn(&row, user);
            if (rc) { csv_close(&c); return rc; }
        }
    }
    csv_close(&c);
    if (rc < 0) {
        set_err(err, err_size, "读取失败: %s", path);
        return -1;
    }
    return 0;
}

/** @copydoc read_plots_csv */
int read_plots_csv(const char *path, PlotFrameFn fn, void *user,
                   char *err, int err_size)
{
    Csv c;
    int ik, iaz, ir, iobj, isw;
    int rc, rc2 = 0, cur_k = INT_MIN, n_pk = 0, dropped = 0;
    Contact *pk;

    if (!csv_open(&c, path, err, err_size)) return -1;
    if (csv_next(&c) != 1) {
        set_err(err, err_size, "空文件或没有表头: %s", path);
        csv_close(&c);
        return -1;
    }
    lower_fields(c.field, c.nfield);
    ik   = find_col(c.field, c.nfield, K_COLS);
    iaz  = find_col(c.field, c.nfield, AZ_COLS);
    ir   = find_col(c.field, c.nfield, R_COLS);
    iobj = find_col(c.field, c.nfield, OBJ_COLS);
    isw  = find_col(c.field, c.nfield, SW_COLS);
    if (ik < 0 || iaz < 0 || ir < 0) {
        set_err(err, err_size, "点迹表缺少必需列: 圈号(k)=%d 方位(az)=%d 距离(r)=%d", ik, iaz, ir);
        csv_close(&c);
        return -1;
    }
    pk = (Contact *)malloc((size_t)ARPA_MAX_PK * sizeof(Contact));
    if (!pk) {
        set_err(err, err_size, "内存不足: 分配 %d 条点迹缓冲失败", ARPA_MAX_PK);
        csv_close(&c);
        return -1;
    }

    while ((rc = csv_next(&c)) == 1) {
        int k;
        if (iaz >= c.nfield || ir >= c.nfield || is_blank(c.field[iaz]) || is_blank(c.field[ir]))
            continue;
        k = parse_i(ik < c.nfield ? c.field[ik] : NULL, 0);
        if (k != cur_k) {                                  /* 换圈：先吐上一圈 */
            if (n_pk > 0 && fn) {
                rc2 = fn(cur_k, pk, n_pk, user);
                if (rc2) goto done;
            }
            cur_k = k;
            n_pk = 0;
        }
        if (n_pk >= ARPA_MAX_PK) { dropped++; continue; }
        pk[n_pk].r   = parse_d(c.field[ir], CSV_NAN);
        pk[n_pk].az  = parse_d(c.field[iaz], CSV_NAN);
        pk[n_pk].obj = (iobj >= 0 && iobj < c.nfield) ? parse_i(c.field[iobj], -1) : -1;
        pk[n_pk].w   = (isw >= 0 && isw < c.nfield) ? parse_d(c.field[isw], 0.0) : 0.0;
        if (isnan(pk[n_pk].az) || isnan(pk[n_pk].r)) {
            set_err(err, err_size, "第 %d 行 az/r 不是数字: az='%s' r='%s'",
                    c.line_no, c.field[iaz], c.field[ir]);
            rc = -1;
            goto done;
        }
        n_pk++;
    }
    if (n_pk > 0 && fn && rc == 0)
        rc2 = fn(cur_k, pk, n_pk, user);                   /* 收尾：最后一圈 */
    if (dropped > 0)
        set_err(err, err_size, "注意: 单圈点迹超过 %d 条，共丢弃 %d 条", ARPA_MAX_PK, dropped);
done:
    free(pk);
    csv_close(&c);
    if (rc < 0 && err && err_size > 0 && err[0] == '\0')
        set_err(err, err_size, "读取失败: %s", path);
    return rc < 0 ? -1 : rc2;
}

/** @copydoc beams_csv_open */
FILE *beams_csv_open(const char *path)
{
    FILE *f = fopen(path, "wb");
    if (!f) return NULL;
    fprintf(f, "\xEF\xBB\xBF" "k,n,t,az,r,len_m,beam_m,w_m,obj_id,truth_id,truth_x,truth_y\r\n");
    return f;
}

/** @copydoc beams_csv_write */
int beams_csv_write(FILE *f, int k, int n, double t, const Contact *c, int n_c,
                    const TruthSnap *truth, int n_truth)
{
    int w = 0;
    if (!f) return 0;
    for (int i = 0; i < n_c; ++i) {
        const TruthSnap *ts = NULL;
        for (int j = 0; j < n_truth; ++j)
            if (truth[j].id == c[i].obj) { ts = &truth[j]; break; }
        if (ts)
            fprintf(f, "%d,%d,%.3f,%.3f,%.1f,,,%.1f,%d,%d,%.1f,%.1f\r\n",
                    k, n, t, c[i].az, c[i].r, c[i].w, c[i].obj,
                    ts->id, ts->x, ts->y);
        else
            fprintf(f, "%d,%d,%.3f,%.3f,%.1f,,,%.1f,%d,,,\r\n",
                    k, n, t, c[i].az, c[i].r, c[i].w, c[i].obj);
        w++;
    }
    return w;
}

/** @copydoc beams_csv_close */
void beams_csv_close(FILE *f)
{
    if (f) fclose(f);
}

/** @copydoc frames_csv_open */
FILE *frames_csv_open(const char *path)
{
    FILE *f = fopen(path, "wb");
    if (!f) return NULL;
    fprintf(f, "\xEF\xBB\xBF" "宽度,距离,角度\r\n");          /* 真机一帧三个数：w(m), r(m), az(deg) */
    return f;
}

/** @copydoc frames_csv_write */
int frames_csv_write(FILE *f, double az, const Contact *c, int n_c)
{
    int w = 0;
    if (!f) return 0;
    for (int i = 0; i < n_c; ++i) {
        fprintf(f, "%.1f,%.1f,%.3f\r\n", c[i].w, c[i].r, az);
        w++;
    }
    return w;
}
