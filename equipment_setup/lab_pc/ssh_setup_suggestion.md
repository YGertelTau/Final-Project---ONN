# SSH setup suggestion: MPLC lab PC

*Written 2026-12-02. This is a plan; none of it is implemented yet.*

**Goal:** control this PC from a remote shell to run code and set up the system. Development happens elsewhere and reaches this PC through git.

## Key constraint (Windows-specific)

Windows OpenSSH runs commands in a hidden background session with no desktop:

- Anything started directly from SSH **cannot open windows on the SLM** (slmsuite fullscreen display).
- **All processes the session started are killed when the connection drops.** Windows has no native tmux or screen.
- tmux inside WSL is not a fix: WSL is cut off from the Windows display and from the camera and power-meter drivers.

## Proposed architecture

```
your shell --ssh--> OpenSSH Server --> `lab` command --> Task Scheduler
                                                         \-> job runs on the logged-in desktop
                                                             (sees SLM display, survives disconnect)
```

A small command-line tool, `lab`, kept in its own git repo:

| Command | Does |
|---|---|
| `lab run <name> -- python script.py` | Starts the job on the real desktop, writes output to `C:\lab\jobs\<name>\log.txt`, returns immediately |
| `lab ps` | Lists running jobs: who started each one, when, and CPU/RAM/GPU use |
| `lab logs <name> -f` | Follows a job's output live; safe to disconnect and reconnect |
| `lab stop <name>` | Stops a job |
| `lab lock` / `lab unlock` | Reserves the hardware for one person |

## The three concerns

1. **Connection drops kill the process.** Task Scheduler owns each job, not the SSH session, so a dropped connection doesn't stop it. Reattach with `lab logs`.
2. **Clashing with another user.**
   - One hardware lock (SLM, camera, power meter, GPU). `lab run` refuses to start while someone else holds it and shows who holds it and since when.
   - One SSH key per person, each labelled with a name, so jobs and logs show who started them even though everyone logs in as `molab`. Per-key labelling on Windows OpenSSH still needs to be checked.
   - Optional pop-up on the console warning that a remote job is running, so nobody at the PC or on RustDesk changes the display layout.
3. **Resource hogging.**
   - Each job runs at below-normal priority, with a Windows-enforced CPU cap and a memory cap (e.g. 16 of 32 GB).
   - Each job has a default maximum runtime (e.g. 12 h) that can be raised per job.
   - The GPU (RTX 3050, 6 GB) can't be shared out between jobs, so the hardware lock covers it.

## Base setup

- OpenSSH Server (built into Windows), **key-only login, passwords off**.
- Firewall: port 22 open only to the university network or VPN. **Ask IT first**, together with the RustDesk question.
- PowerShell 7 as the default SSH shell (works better over SSH than the built-in 5.1).
- Collect each lab member's **public** SSH key.

## Related: GitHub access on a shared account

This PC is logged in to GitHub as the personal account **YGertelTau**, so anyone using the shared Windows account can push to all of that account's private repos. Because this PC mainly *pulls* code, prefer:

- read-only **deploy keys** for each project repo, or a lab GitHub organization,
- then run `gh auth logout` on this PC.

## Open items

- [ ] IT approval: SSH port and RustDesk
- [ ] Install OpenSSH Server and turn on key-only login (one admin prompt)
- [ ] Collect lab members' public keys
- [ ] Build the `lab` tool (its own repo)
- [ ] Decide on GitHub access (deploy keys or org) and log out the personal account
