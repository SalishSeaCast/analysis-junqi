# Nibi 集群任务查询命令（Slurm）

适用于在 Nibi 上通过 SalishSeaCmd（`salishsea run`）提交的 SalishSea / NEMO 模型任务。登录 Nibi 后，在终端中运行以下命令即可。

## 查看当前提交的任务

```bash
squeue -u $USER
```

也可以指定自己的用户名：

```bash
squeue -u junqiqiu
```

显示当前正在排队或运行的任务。

| 字段 | 含义 |
| --- | --- |
| JOBID | 任务编号 |
| PARTITION | 任务所属分区 |
| NAME | 任务名称 |
| ST | 任务状态 |
| TIME | 已经运行的时间（不是排队时间） |
| NODES | 节点数量 |
| NODELIST(REASON) | 运行节点或排队原因 |

常见任务状态：

| 状态 | 含义 |
| --- | --- |
| PD (PENDING) | 正在排队 |
| R (RUNNING) | 正在运行 |
| CG (COMPLETING) | 正在结束及清理资源 |
| COMPLETED | 正常完成 |
| FAILED | 运行失败 |
| CANCELLED | 任务被取消 |
| TIMEOUT | 超过申请的运行时限 |

## 查看任务为什么一直在排队

```bash
squeue -u $USER -o "%.12i %.40j %.2t %.10M %.10l %.6D %.6C %R"
```

这个命令额外显示任务名称、运行时间上限、CPU 数量等信息。重点查看最后一列 `REASON`。

| REASON | 含义 |
| --- | --- |
| Priority | 其他任务具有更高的调度优先级 |
| Resources | 当前没有足够的可用资源满足任务请求 |
| QOSGrpCpuLimit | 所属 QoS 的 CPU 使用量达到限制 |
| AssocGrpCpuLimit | 所属计算关联（账户等）的 CPU 使用量达到限制 |
| Dependency | 正在等待依赖任务满足条件 |
| JobHeldUser | 任务被用户暂停调度 |

如果显示 `Priority` 或 `Resources`，通常是调度或资源问题，并不代表模型代码出错。不过，申请的 CPU、内存和运行时长也可能影响等待时间。

## 查看任务预计什么时候开始运行

```bash
squeue -u $USER --start
```

- `START_TIME`：Slurm 预计的开始运行时间。
- `N/A`：目前没有可用的开始时间估计。
- 预计时间并非保证，会随集群资源和其他任务变化。

## 查看某一个任务的详细信息

```bash
scontrol show job JOBID
```

将 `JOBID` 替换为实际的任务编号，例如：

```bash
scontrol show job 12345678
```

重点查看：

| 字段 | 含义 |
| --- | --- |
| JobState | 任务状态 |
| Reason | 排队或其他状态的原因 |
| SubmitTime | 提交时间 |
| EligibleTime | 开始具备调度资格的时间 |
| StartTime | 实际或预计开始时间 |
| TimeLimit | 申请的最长运行时间 |
| NumNodes | 节点数量 |
| NumCPUs | CPU 数量 |
| ReqTRES | 申请的计算资源 |
| StdOut / StdErr | 标准输出 / 错误日志文件路径（若有） |

## 查看历史任务

`squeue` 通常只显示当前排队或运行的任务。如果任务消失了，可以用 `sacct` 查询历史记录。

查看最近 7 天的任务（日期自动计算）：

```bash
sacct -u $USER -S "$(date -d '7 days ago' +%F)" \
  --format=JobID,JobName%40,State,Submit,Start,Elapsed,ExitCode
```

也可以指定起始日期，例如 2026 年 11 月 29 日：

```bash
sacct -u $USER -S 2026-11-29 \
  --format=JobID,JobName%40,State,Submit,Start,Elapsed,ExitCode
```

只查询某个任务：

```bash
sacct -j JOBID --format=JobID,JobName%40,State,Elapsed,ExitCode
```

`ExitCode` 为 `0:0` 一般表示进程正常退出，但模型结果是否完整仍需结合运行日志确认。



## 日常速查

| 目的 | 命令 |
| --- | --- |
| 查看当前任务 | `squeue -u $USER` |
| 查看预计开始时间 | `squeue -u $USER --start` |
| 查看任务详情 | `scontrol show job JOBID` |
| 查看今天的历史任务 | `sacct -u $USER -S today` |
| 查询某个历史任务 | `sacct -j JOBID` |

**如果任务排队很久：** 先查看 `REASON` 和预计开始时间，再检查申请的资源是否合理。不要因为等待时间长就直接取消并重新提交，否则可能失去原任务已积累的排队优先级。

## 参考文档

- [SalishSea MEOPAR — Nibi](https://salishsea-meopar-docs.readthedocs.io/en/latest/code-notes/salishsea-nemo/quickstart/nibi.html)
- [Slurm squeue](https://slurm.schedmd.com/squeue.html)
- [Slurm scontrol](https://slurm.schedmd.com/scontrol.html)
- [Slurm sacct](https://slurm.schedmd.com/sacct.html)
