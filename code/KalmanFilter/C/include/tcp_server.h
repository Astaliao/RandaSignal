/**
 * @file    tcp_server.h
 * @brief   显控 TCP 服务端 —— 独立网络模块（与跟踪算法零耦合）
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 职责：把每圈 Pkt 序列化为一行 JSON（字段与显控 PktFeed::parse 完全对齐），
 *       通过本地 TCP 广播给显控（Qt 工程），显控逐行 readLine 解析即可。
 *
 * 设计要点：
 *   1. 零侵入：不依赖任何算法代码，只使用对外数据包 Pkt（arpa_types.h）。
 *   2. 单线程友好：主回放线程每圈调 tcp_server_send_pkt()，内部非阻塞收发，
 *      绝不阻塞回放；未启动/无客户端时自动 no-op 返回。
 *      "连接后输入 start 才开始发送"由 main.c 的控制台门控负责，本模块不解析命令。
 *   3. 断线自愈 + 补发：内置 200 帧历史环缓冲，显控任意时刻接入立即整批补发，
 *      覆盖回放瞬间跑完导致显控接不到数据的问题。
 *   4. 跨平台：Windows(Winsock2) / Linux(BSD socket)，同一份源码。
 *
 * 用法（main.c 仅需这 3 行）：
 *   tcp_server_init(port);            // 启动监听（失败返回 0）
 *   tcp_server_send_pkt(&pkt);        // 每圈处理完成后调用
 *   tcp_server_close();               // 程序退出前释放
 */
#ifndef TCP_SERVER_H
#define TCP_SERVER_H

#include "arpa_types.h"               /* 仅依赖对外数据包类型 */

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief  启动本地 TCP 服务，监听本机 port 端口，等显控接入
 * @param[in] port 端口号（建议 12345 等高位端口）
 * @return 1 成功；0 失败（端口被占用 / 系统无 socket）
 * @note   重复 init 前先 close；失败后 send_pkt 保持 no-op。
 */
int tcp_server_init(int port);

/**
 * @brief  轮询：先尝试接入挂起的新显控，再返回当前是否已有在线客户端
 * @return 1 至少一个显控已接入；0 还没有（继续等待）
 * @note   配合 main.c 门控：无连接时主程序每 200 ms 轮询一次，直到返回 1。
 */
int tcp_server_has_client(void);

/**
 * @brief  把一帧 Pkt 序列化为一行 JSON 并广播给所有已接入的客户端
 * @param[in] p 对外数据包（api_frame 的返回值，调用时仍有效）
 * @return 成功投递的客户端数；未启动/无客户端返回 0（安全 no-op）
 * @note   ① 内部立即完成序列化与拷贝，不保留 p 指针；
 *         ② 每次调用先尝试接入新客户端，并自动补发历史帧；
 *         ③ 对端断开自动清理，不影响回放主循环。
 */
int tcp_server_send_pkt(const Pkt *p);

/**
 * @brief  关闭服务：断开所有客户端、释放资源
 * @return 无
 * @note   幂等，可重复调用；close 后 send_pkt 回到 no-op。
 */
void tcp_server_close(void);

#ifdef __cplusplus
}
#endif

#endif /* TCP_SERVER_H */