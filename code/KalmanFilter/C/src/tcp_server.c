/**
 * @file    tcp_server.c
 * @brief   显控 TCP 服务端实现（Windows Winsock2 / Linux BSD socket）
 * @author  lqy
 * @date    2026-11-30
 * @version 1.1
 *
 * 职责：等待显控接入（非阻塞 accept）、把每圈 Pkt 序列化为一行 JSON 推送、
 *       后接入的显控自动补发最近历史帧、对端断开自动清理。
 *
 * 门控说明：本模块不判断"是否开始推流"。main.c 先等显控接入、再等控制台输入
 * start，之后才逐圈调用 tcp_server_send_pkt()；start 之前本模块不会被调用。
 *
 * 帧格式：JSON 行（每帧一行，行尾 \n），显控按 \n 切行解析。
 *   Pkt.k / t / dt              → 顶层 "k"/"t"/"dt"
 *   n_plot/n_meas/n_trk/n_conf  → "stats":{...}
 *   window.(xmin,xmax,ymin,ymax)→ "window":{...}
 *   plots[]/meas[]/tracks[]     → 同名数组；tracks 内含 "hist" 历史点数组
 *   truth[]                    → 可选真值 [{id,x,y}]，显控叠加真值轨迹
 *
 * 线程模型：单线程（回放主循环直接调用），全部非阻塞，无锁。
 */
#include "tcp_server.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------- 平台宏 ----------------------------------------- */
#ifdef _WIN32
    #ifndef WIN32_LEAN_AND_MEAN
    #define WIN32_LEAN_AND_MEAN
    #endif
    #include <winsock2.h>
    #include <ws2tcpip.h>
    #include <windows.h>          /* Sleep（等待/重试循环用） */
    #pragma comment(lib, "ws2_32.lib")
    typedef SOCKET sock_t;
    #define SOCK_BAD(s)   ((s) == INVALID_SOCKET)
    #define CLOSE_SOCK(s) closesocket(s)
    #define WANT_AGAIN()  (WSAGetLastError() == WSAEWOULDBLOCK)
#else
    #include <sys/types.h>
    #include <sys/socket.h>
    #include <netinet/in.h>
    #include <arpa/inet.h>
    #include <unistd.h>
    #include <fcntl.h>
    #include <time.h>
    #include <errno.h>
    typedef int sock_t;
    #define SOCK_BAD(s)   ((s) < 0)
    #define CLOSE_SOCK(s) close(s)
    #define WANT_AGAIN()  (errno == EAGAIN || errno == EWOULDBLOCK)
#endif

/* ------------------------- 常量 ------------------------------------------- */
#define TCP_MAX_CLIENTS 8               /* 最多同时接入的显控 */
#define TCP_HIST_CAP    200             /* 历史帧环缓冲容量（显控后接入补发用） */
#define TCP_MAXLEN      (4u*1024u*1024u) /* 单帧 JSON 长度上限 */
#define TCP_SEND_SPINS  50              /* 对端写缓冲忙时的最大重试（1 ms/次） */

/* ------------------------- 状态 ------------------------------------------- */
static sock_t g_listen = (sock_t)-1;  /* 监听 socket，无效值表示未启动 */
static sock_t g_cli[TCP_MAX_CLIENTS]; /* 客户端 socket 数组 */
static char  *g_buf   = NULL;         /* 序列化工作缓冲 */
static char  *g_hist[TCP_HIST_CAP];   /* 历史帧 JSON 行 */
static size_t g_len[TCP_HIST_CAP];    /* 历史帧长度（含行尾 \n） */
static int    g_n;                    /* 历史帧数量（封顶 CAP） */
static int    g_head;                 /* 环缓冲下一个写入下标 */

/* ------------------------- 内部工具 --------------------------------------- */

/** 毫秒睡眠（Windows Sleep / POSIX nanosleep） */
static void tcp_sleep_ms(int ms)
{
#ifdef _WIN32
    Sleep((DWORD)ms);
#else
    struct timespec ts;
    ts.tv_sec = ms / 1000;
    ts.tv_nsec = (long)(ms % 1000) * 1000000L;
    nanosleep(&ts, NULL);
#endif
}

/** 设置 socket 非阻塞 */
static void set_nonblock(sock_t s)
{
#ifdef _WIN32
    u_long one = 1;
    ioctlsocket(s, FIONBIO, &one);
#else
    int fl = fcntl(s, F_GETFL, 0);
    fcntl(s, F_SETFL, fl | O_NONBLOCK);
#endif
}

/** 写入历史环缓冲（拷贝一份，调用后 p 指针可作废） */
static void hist_store(const char *json, size_t len)
{
    free(g_hist[g_head]);
    g_hist[g_head] = malloc(len);
    if (g_hist[g_head]) {
        memcpy(g_hist[g_head], json, len);
        g_len[g_head] = len;
    } else {
        g_len[g_head] = 0;
    }
    g_head = (g_head + 1) % TCP_HIST_CAP;
    if (g_n < TCP_HIST_CAP) g_n++;
}

/**
 * @brief  非阻塞发送一整行（要么整行发完，要么断开该客户端，保证行对齐）
 * @param[in] s     客户端 socket
 * @param[in] data  数据起点
 * @param[in] len   字节数
 * @return 0 完整发出；-1 连接已坏 / 对端长时间收不动，调用方应断开
 */
static int send_all(sock_t s, const char *data, size_t len)
{
    int spins = 0;
    while (len > 0) {
        int n = (int)send(s, data, (int)len, 0);
        if (n > 0) {
            data += n;
            len  -= (size_t)n;
            spins = 0;
            continue;
        }
        if (n < 0 && WANT_AGAIN()) {
            if (++spins > TCP_SEND_SPINS) return -1;   /* 断开，避免残行串帧 */
            tcp_sleep_ms(1);
            continue;
        }
        return -1;                                     /* RST 等硬错误 */
    }
    return 0;
}

/** 检查并清理断开的客户端；返回当前在线数 */
static int poll_clients(void)
{
    int alive = 0;
    for (int i = 0; i < TCP_MAX_CLIENTS; ++i) {
        if (SOCK_BAD(g_cli[i])) continue;
        char tmp[64];
        int n = (int)recv(g_cli[i], tmp, sizeof(tmp), MSG_PEEK);
        if (n == 0) {                          /* 对端已正常关闭 */
            CLOSE_SOCK(g_cli[i]);
            g_cli[i] = (sock_t)-1;
            printf("TCP: 显控已断开\n");
            continue;
        }
        if (n < 0 && !WANT_AGAIN()) {          /* 连接异常 */
            CLOSE_SOCK(g_cli[i]);
            g_cli[i] = (sock_t)-1;
            printf("TCP: 显控连接异常，已清理\n");
            continue;
        }
        alive++;                               /* n > 0：收到上行数据（忽略）；n<0 且忙：正常 */
    }
    return alive;
}

/** 尝试接入挂起的新客户端（接到无为止），接入后立即补发历史帧 */
static void accept_pending(void)
{
    for (;;) {
        struct sockaddr_in ca;
        socklen_t cl = (socklen_t)sizeof(ca);
        sock_t c = accept(g_listen, (struct sockaddr *)&ca, &cl);
        if (SOCK_BAD(c)) return;             /* 无非阻塞连接了 */

        int slot = -1;
        for (int i = 0; i < TCP_MAX_CLIENTS; ++i)
            if (SOCK_BAD(g_cli[i])) { slot = i; break; }
        if (slot < 0) { CLOSE_SOCK(c); return; }   /* 客户端满，丢弃新连接 */

        set_nonblock(c);
        g_cli[slot] = c;
        char ip[64] = "?";
        inet_ntop(AF_INET, &ca.sin_addr, ip, sizeof(ip));
        printf("TCP: 显控已接入 (%s:%d)\n", ip, (int)ntohs(ca.sin_port));

        /* 按时间从旧到新补发历史帧（start 之前没有历史，不会补发） */
        for (int i = 1; i <= g_n; ++i) {
            int idx = (g_head - i + TCP_HIST_CAP) % TCP_HIST_CAP;
            if (!g_hist[idx] || !g_len[idx]) continue;
            if (send_all(c, g_hist[idx], g_len[idx]) != 0) {
                CLOSE_SOCK(c);
                g_cli[slot] = (sock_t)-1;
                break;
            }
        }
    }
}

/** 状态枚举 → 显控字符串（tentative/confirmed/coasting） */
static const char *state_name(int status)
{
    switch (status) {
    case TRK_TENTATIVE: return "tentative";
    case TRK_CONFIRMED: return "confirmed";
    case TRK_COASTING:  return "coasting";
    default:            return "deleted";
    }
}

/** Pkt → 一行 JSON（与显控解析的 key 完全对齐） */
static int pkt_to_json(const Pkt *p, char *buf, size_t cap)
{
    size_t off = 0;
#define APP(...) do { \
        int _n = snprintf(buf + off, cap - off, __VA_ARGS__); \
        if (_n < 0 || (size_t)_n >= cap - off) return -1; \
        off += (size_t)_n; } while (0)

    APP("{\"k\":%d,\"t\":%.1f,\"dt\":%.1f,"
        "\"stats\":{\"n_plot\":%d,\"n_meas\":%d,\"n_trk\":%d,\"n_conf\":%d},"
        "\"window\":{\"xmin\":%.1f,\"xmax\":%.1f,\"ymin\":%.1f,\"ymax\":%.1f},"
        "\"plots\":[",
        p->k, p->t, p->dt,
        p->n_plot, p->n_meas, p->n_trk, p->n_conf,
        p->window.xmin, p->window.xmax, p->window.ymin, p->window.ymax);
    for (int i = 0; i < p->n_plot; ++i) {
        const PlotSnap *s = &p->plots[i];
        APP("%s{\"x\":%.1f,\"y\":%.1f,\"r\":%.1f,\"az\":%.2f}",
            i ? "," : "", s->x, s->y, s->r, s->az);
    }
    APP("],\"meas\":[");
    for (int i = 0; i < p->n_meas; ++i) {
        const MeasSnap *m = &p->meas[i];
        APP("%s{\"x\":%.1f,\"y\":%.1f,\"r\":%.1f,\"az\":%.2f,\"n\":%d}",
            i ? "," : "", m->x, m->y, m->r, m->az, m->n);
    }
    APP("],\"tracks\":[");
    for (int i = 0; i < p->n_trk; ++i) {
        const TrackSnap *t = &p->tracks[i];
        APP("%s{\"id\":%d,\"status\":\"%s\",\"x\":%.1f,\"y\":%.1f,"
            "\"kn\":%.2f,\"cog\":%.1f,\"ax\":%.1f,\"ay\":%.1f,"
            "\"hits\":%d,\"miss\":%d,\"age\":%d,\"hist\":[",
            i ? "," : "", t->id, state_name(t->status),
            t->x, t->y, t->kn, t->cog, t->ax, t->ay,
            t->hits, t->miss, t->age);
        for (int h = 0; h < t->hist_n; ++h) {
            const HistPoint *hp = &t->hist[h];
            APP("%s{\"x\":%.1f,\"y\":%.1f}", h ? "," : "", hp->x, hp->y);
        }
        APP("]}");
    }
    APP("],\"truth\":[");
    for (int i = 0; i < p->n_truth; ++i) {
        const TruthSnap *t = &p->truth[i];
        APP("%s{\"id\":%d,\"x\":%.1f,\"y\":%.1f}",
            i ? "," : "", t->id, t->x, t->y);
    }
    APP("]}\n");                       /* 行尾 \n：显控一次 readLine 一帧 */
    return (int)off;
#undef APP
}

/* ------------------------- 对外接口 --------------------------------------- */

int tcp_server_init(int port)
{
    if (!SOCK_BAD(g_listen)) tcp_server_close();      /* 幂等：先关旧的 */

    if (!g_buf) {
        g_buf = malloc(TCP_MAXLEN);
        if (!g_buf) return 0;
    }
#ifdef _WIN32
    WSADATA wsa;
    if (WSAStartup(MAKEWORD(2, 2), &wsa) != 0) return 0;
#endif
    sock_t s = socket(AF_INET, SOCK_STREAM, 0);
    if (SOCK_BAD(s)) return 0;

    int one = 1;
    setsockopt(s, SOL_SOCKET, SO_REUSEADDR, (const char *)&one, sizeof(one));

    struct sockaddr_in a;
    memset(&a, 0, sizeof(a));
    a.sin_family = AF_INET;
    a.sin_addr.s_addr = htonl(INADDR_ANY);
    a.sin_port = htons((unsigned short)port);
    if (bind(s, (struct sockaddr *)&a, sizeof(a)) != 0) { CLOSE_SOCK(s); return 0; }
    if (listen(s, 4) != 0) { CLOSE_SOCK(s); return 0; }
    set_nonblock(s);

    g_listen = s;
    for (int i = 0; i < TCP_MAX_CLIENTS; ++i) g_cli[i] = (sock_t)-1;
    for (int i = 0; i < TCP_HIST_CAP; ++i) { g_hist[i] = NULL; g_len[i] = 0; }
    g_n = g_head = 0;
    printf("TCP: 本地服务已启动，监听端口 %d（等待显控接入...）\n", port);
    return 1;
}

int tcp_server_has_client(void)
{
    if (SOCK_BAD(g_listen)) return 0;
    accept_pending();
    return poll_clients() > 0;
}

int tcp_server_send_pkt(const Pkt *p)
{
    if (SOCK_BAD(g_listen) || !p || !g_buf) return 0;  /* 未启动：安全 no-op */

    accept_pending();                                  /* 先接入新显控并补发历史 */
    poll_clients();                                    /* 清理断线 */
    int len = pkt_to_json(p, g_buf, TCP_MAXLEN);
    if (len <= 0) return 0;

    hist_store(g_buf, (size_t)len);                    /* 入环，供后接入补发 */

    int n_sent = 0;
    for (int i = 0; i < TCP_MAX_CLIENTS; ++i) {
        if (SOCK_BAD(g_cli[i])) continue;
        if (send_all(g_cli[i], g_buf, (size_t)len) == 0) {
            n_sent++;
        } else {                                       /* 断线自愈 */
            CLOSE_SOCK(g_cli[i]);
            g_cli[i] = (sock_t)-1;
            printf("TCP: 显控发送失败，已断开\n");
        }
    }
    return n_sent;
}

void tcp_server_close(void)
{
    for (int i = 0; i < TCP_MAX_CLIENTS; ++i) {
        if (!SOCK_BAD(g_cli[i])) { CLOSE_SOCK(g_cli[i]); g_cli[i] = (sock_t)-1; }
    }
    if (!SOCK_BAD(g_listen)) {
        CLOSE_SOCK(g_listen);
        g_listen = (sock_t)-1;
    }
    for (int i = 0; i < TCP_HIST_CAP; ++i) {
        free(g_hist[i]); g_hist[i] = NULL; g_len[i] = 0;
    }
    free(g_buf); g_buf = NULL;
    g_n = g_head = 0;
#ifdef _WIN32
    WSACleanup();
#endif
    printf("TCP: 服务已关闭\n");
}
