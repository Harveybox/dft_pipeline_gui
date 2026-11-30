"""Small SSH/SFTP transport layer for the Gaussian LSF workflow."""

from __future__ import annotations

import os
import shlex
import subprocess
import time
import base64
import ctypes
import hashlib
import json
import tempfile
import threading
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

from ctypes import POINTER, Structure, byref, c_byte, c_void_p, cast, create_string_buffer, string_at, wintypes

try:
    import paramiko
except ImportError:  # key-based OpenSSH transport works without Paramiko
    paramiko = None


@dataclass
class CommandResult:
    returncode: int
    stdout: str
    stderr: str
    command: list[str]


class ConnectionPausedError(RuntimeError):
    """A failed handshake/authentication pauses subsequent connection attempts."""


_sessions = threading.local()
_connect_lock = threading.Lock()
_last_connect = 0.0
_cooldown_until = 0.0
_cooldown_reason = ""
# Shared by GUI and short-lived pipeline subprocesses, across alternate IPs.
def _shared_state_dir() -> Path:
    if os.name == "nt":
        base = os.environ.get("LOCALAPPDATA") or tempfile.gettempdir()
        folder = Path(base) / "dft_pipeline_ssh"
    else:
        folder = Path.home() / ".cache" / "dft_pipeline_ssh"
    try:
        folder.mkdir(parents=True, exist_ok=True)
        return folder
    except OSError:
        return Path(tempfile.gettempdir())


_user_token = hashlib.sha256((os.environ.get("USERNAME", "") + str(Path.home())).encode()).hexdigest()[:16]
_state_dir = _shared_state_dir()
_cooldown_file = _state_dir / f"dft_ssh_pause_{_user_token}.json"
_gate_file = _state_dir / f"dft_ssh_connect_{_user_token}.lock"
CONNECTION_PAUSE_SECONDS = 30
CONNECTION_PAUSED_EXIT = 75


def _session_key(config):
    remote = _remote(config)
    port = remote.get("port")
    normalized_port = str(port).strip() if port not in (None, "") else "22"
    auth = str(remote.get("auth_method") or "ssh_key").strip().lower()
    return (str(remote.get("host") or "").strip(), normalized_port,
            str(remote.get("user") or "").strip(), auth,
            str(remote.get("_password") or ""),
            str(remote.get("ssh_key") or "").strip(), str(remote.get("ssh_extra_args") or "").strip())


def _check_connection_pause():
    until, reason = _cooldown_until, _cooldown_reason
    try:
        if _cooldown_file.is_file():
            saved = json.loads(_cooldown_file.read_text(encoding="utf-8"))
            if float(saved.get("until", 0)) > until:
                until, reason = float(saved["until"]), str(saved.get("reason", "连接失败"))
    except (OSError, ValueError, TypeError, KeyError):
        pass
    remaining = int(until - time.time() + 1)
    if remaining > 0:
        raise ConnectionPausedError(
            f"SSH 连接已暂停，约 {remaining} 秒后可手动重试。原因：{reason}。"
            "暂停期间不会尝试其他 IP；这不表示服务器一定封禁。可使用离线 summary。"
        )


def _pause_connections(reason):
    global _cooldown_until, _cooldown_reason
    _cooldown_until = time.time() + CONNECTION_PAUSE_SECONDS
    _cooldown_reason = reason
    payload = json.dumps({"until": _cooldown_until, "reason": reason})
    try:
        _cooldown_file.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=_cooldown_file.parent,
            prefix=".pause_", suffix=".tmp", delete=False,
        ) as handle:
            tmp_path = Path(handle.name)
            handle.write(payload)
        try:
            tmp_path.replace(_cooldown_file)
        finally:
            tmp_path.unlink(missing_ok=True)
    except OSError:
        pass


@contextmanager
def _connection_gate():
    """Serialize handshakes across the GUI and CLI subprocesses on this PC."""
    with _connect_lock:
        fd = os.open(str(_gate_file), os.O_RDWR | os.O_CREAT, 0o600)
        handle = os.fdopen(fd, "r+b", buffering=0)
        locked = False
        try:
            if os.fstat(fd).st_size == 0:
                handle.write(b" ")
            deadline = time.monotonic() + 5
            while not locked:
                try:
                    handle.seek(0)
                    if os.name == "nt":
                        import msvcrt
                        msvcrt.locking(fd, msvcrt.LK_NBLCK, 1)
                    else:
                        import fcntl
                        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    locked = True
                except OSError:
                    if time.monotonic() >= deadline:
                        raise ConnectionPausedError("已有 SSH 握手正在进行，本次不再建立连接。请等待当前操作结束后手动重试。")
                    time.sleep(0.05)
            _check_connection_pause()
            handle.seek(1)
            try:
                last = float(handle.read().decode("ascii") or 0)
            except ValueError:
                last = 0
            delay = 2 - (time.time() - last)
            if delay > 0:
                time.sleep(min(delay, 2))
            handle.seek(1)
            handle.write(str(time.time()).encode("ascii"))
            handle.truncate()
            yield
        finally:
            if locked:
                handle.seek(0)
                if os.name == "nt":
                    import msvcrt
                    msvcrt.locking(fd, msvcrt.LK_UNLCK, 1)
                else:
                    import fcntl
                    fcntl.flock(fd, fcntl.LOCK_UN)
            handle.close()


@contextmanager
def connection_scope(config):
    """Lazily share one SSH client and SFTP channel for a complete operation.

    Thread-local and nested: workers never concurrently use another worker's
    SFTP channel. Connections close at scope exit, with no automatic reconnect.
    """
    previous = getattr(_sessions, "current", None)
    if previous is not None and previous["key"] == _session_key(config):
        yield
        return
    remote_timeout = _remote(config).get("timeout_seconds", 300)
    try:
        remote_timeout = max(120, int(remote_timeout))
    except (TypeError, ValueError):
        remote_timeout = 300
    session = {
        "key": _session_key(config), "client": None, "sftp": None, "failure": "",
        "transfer_timeout": remote_timeout,
    }
    _sessions.current = session
    try:
        yield
    finally:
        for key in ("sftp", "client"):
            if session[key] is not None:
                try:
                    session[key].close()
                except Exception:
                    pass
        _sessions.current = previous


@contextmanager
def _borrow_client(config):
    session = getattr(_sessions, "current", None)
    if session is None or session["key"] != _session_key(config):
        with connection_scope(config):
            with _borrow_client(config) as client:
                yield client
        return
    if session["failure"]:
        raise ConnectionPausedError(session["failure"])
    try:
        if session["client"] is None:
            session["client"] = _connect_paramiko(config)
        yield session["client"]
    except ConnectionPausedError as exc:
        session["failure"] = str(exc)
        raise
    except (EOFError, TimeoutError, ConnectionError) as exc:
        _pause_connections("SSH 会话中断")
        session["failure"] = f"SSH 会话中断；已暂停新连接 {CONNECTION_PAUSE_SECONDS} 秒，不自动重连。"
        raise ConnectionPausedError(session["failure"]) from exc
    except OSError as exc:
        # Paramiko raises plain OSError("Socket is closed") when the underlying
        # transport drops mid-SFTP. Distinguish that from normal SFTP FileNotFoundError/PermissionError.
        message = str(exc).lower()
        if isinstance(exc, FileNotFoundError) or "no such file" in message:
            raise
        if "socket is closed" in message or "broken pipe" in message or "connection" in message or "timed out" in message:
            _pause_connections("SSH 会话中断")
            session["failure"] = f"SSH 会话中断；已暂停新连接 {CONNECTION_PAUSE_SECONDS} 秒，不自动重连。"
            raise ConnectionPausedError(session["failure"]) from exc
        raise
    except Exception as exc:
        if paramiko is not None and isinstance(exc, paramiko.SSHException):
            _pause_connections("SSH 会话中断")
            session["failure"] = f"SSH 会话中断；已暂停新连接 {CONNECTION_PAUSE_SECONDS} 秒，不自动重连。"
            raise ConnectionPausedError(session["failure"]) from exc
        raise


def _session_sftp(client):
    session = _sessions.current
    if session["sftp"] is None:
        session["sftp"] = client.open_sftp()
        session["sftp"].get_channel().settimeout(session.get("transfer_timeout", 300))
    return session["sftp"]


class _DataBlob(Structure):
    _fields_ = [("cbData", wintypes.DWORD), ("pbData", POINTER(c_byte))]


def _dpapi_crypt(data: bytes, *, decrypt: bool) -> bytes:
    if os.name != "nt":
        raise RuntimeError("Saved passwords can only be decrypted on the Windows account that saved them.")
    source_buffer = create_string_buffer(data)
    source = _DataBlob(len(data), cast(source_buffer, POINTER(c_byte)))
    destination = _DataBlob()
    crypt32 = ctypes.WinDLL("crypt32", use_last_error=True)
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    if decrypt:
        function = crypt32.CryptUnprotectData
        description = wintypes.LPWSTR()
        function.argtypes = [
            POINTER(_DataBlob), POINTER(wintypes.LPWSTR), POINTER(_DataBlob), c_void_p,
            c_void_p, wintypes.DWORD, POINTER(_DataBlob),
        ]
        function.restype = wintypes.BOOL
        succeeded = function(byref(source), byref(description), None, None, None, 0, byref(destination))
    else:
        function = crypt32.CryptProtectData
        function.argtypes = [
            POINTER(_DataBlob), wintypes.LPCWSTR, POINTER(_DataBlob), c_void_p,
            c_void_p, wintypes.DWORD, POINTER(_DataBlob),
        ]
        function.restype = wintypes.BOOL
        succeeded = function(byref(source), "Gaussian DFT cluster password", None, None, None, 0, byref(destination))
    if not succeeded:
        raise ctypes.WinError(ctypes.get_last_error())
    try:
        return string_at(destination.pbData, destination.cbData)
    finally:
        kernel32.LocalFree.argtypes = [c_void_p]
        kernel32.LocalFree.restype = c_void_p
        kernel32.LocalFree(cast(destination.pbData, c_void_p))
        if decrypt and description:
            kernel32.LocalFree(cast(description, c_void_p))


def protect_password(password: str) -> str:
    """Protect a saved GUI password with Windows DPAPI for the current user."""
    if not password:
        return ""
    ciphertext = base64.b64encode(_dpapi_crypt(password.encode("utf-8"), decrypt=False)).decode("ascii")
    return "dpapi:" + ciphertext


def unprotect_password(protected: str) -> str:
    """Decrypt a DPAPI value previously returned by protect_password."""
    if not protected:
        return ""
    try:
        prefix, ciphertext = protected.split(":", 1)
        if prefix != "dpapi":
            raise ValueError
        encrypted = base64.b64decode(ciphertext, validate=True)
        return _dpapi_crypt(encrypted, decrypt=True).decode("utf-8")
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        raise ValueError("The saved cluster password could not be decoded on this Windows account.") from exc


def _remote(config: dict[str, Any]) -> dict[str, Any]:
    return config.get("remote", {})


def _target(config: dict[str, Any]) -> str:
    remote = _remote(config)
    host = str(remote.get("host") or "").strip()
    user = str(remote.get("user") or "").strip()
    if not host:
        raise ValueError("Set remote.host in config.json")
    if user and "@" not in host:
        return f"{user}@{host}"
    return host


def _uses_password(config: dict[str, Any]) -> bool:
    return str(_remote(config).get("auth_method") or "ssh_key").lower() == "password"


def _uses_shared_client(config):
    # Scoped batches must reuse authentication for keys as well as passwords.
    session = getattr(_sessions, "current", None)
    return _uses_password(config) or (session is not None and session["key"] == _session_key(config))


def _ssh_args(config: dict[str, Any], *, scp: bool = False) -> list[str]:
    remote = _remote(config)
    args = ["scp" if scp else "ssh"]
    args.extend(["-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "-o", "ConnectionAttempts=1"])
    port = str(remote.get("port") or "").strip()
    if port:
        args.extend(["-P" if scp else "-p", port])
    key = str(remote.get("ssh_key") or "").strip()
    if key:
        args.extend(["-i", os.path.expanduser(key)])
    extra = remote.get("ssh_extra_args", [])
    if isinstance(extra, str):
        extra = shlex.split(extra)
    args.extend(str(value) for value in extra)
    return args


def _connect_paramiko(config: dict[str, Any]):
    if paramiko is None:
        raise RuntimeError(
            "Shared SSH/SFTP connections require Paramiko. Install it with "
            "'.venv\\Scripts\\python.exe -m pip install -r dft_pipeline\\requirements.txt'."
        )
    remote = _remote(config)
    password = remote.get("_password")
    password_login = _uses_password(config)
    if password_login and not password:
        raise ValueError("Enter the cluster password in Cluster Settings or restore the saved password.")
    host = str(remote.get("host") or "").strip()
    if password_login and "@" in host:
        raise ValueError("For password login, enter host and user in their separate fields.")
    options = {}
    username = str(remote.get("user") or "").strip()
    port = remote.get("port")
    if not password_login:
        if remote.get("ssh_extra_args"):
            raise ValueError("共享密钥连接请将 SSH 选项写入 ~/.ssh/config，并清空额外 SSH 参数。")
        if "@" in host:
            embedded_user, host = host.rsplit("@", 1)
            username = username or embedded_user
        ssh_config_path = Path.home() / ".ssh" / "config"
        if ssh_config_path.is_file():
            ssh_config = paramiko.SSHConfig()
            with ssh_config_path.open(encoding="utf-8") as handle:
                ssh_config.parse(handle)
            options = ssh_config.lookup(host)
        if options.get("proxyjump") and not options.get("proxycommand"):
            raise ValueError("共享密钥连接需要 ProxyCommand；当前 SSH 配置仅设置了 ProxyJump。")
        host = options.get("hostname", host)
        username = username or options.get("user", "")
        port = port or options.get("port", 22)
    global _last_connect
    with _connection_gate():
        _check_connection_pause()
        spacing = 2.0 - (time.monotonic() - _last_connect)
        if spacing > 0:
            time.sleep(spacing)
        _last_connect = time.monotonic()
        client = paramiko.SSHClient()
        try:
            client.load_system_host_keys()
            client.set_missing_host_key_policy(paramiko.AutoAddPolicy())
            connect_options = dict(hostname=host, port=int(port or 22), username=username or None,
                                   timeout=15, banner_timeout=30, auth_timeout=20,
                                   look_for_keys=not password_login, allow_agent=not password_login)
            if password_login:
                connect_options["password"] = str(password)
            else:
                key = str(remote.get("ssh_key") or "").strip()
                identities = [os.path.expanduser(key)] if key else options.get("identityfile", [])
                if identities:
                    connect_options["key_filename"] = identities
                if options.get("proxycommand"):
                    connect_options["sock"] = paramiko.ProxyCommand(options["proxycommand"])
            client.connect(**connect_options)
            transport = client.get_transport()
            if transport is not None:
                transport.set_keepalive(30)
            return client
        except Exception as exc:
            client.close()
            reason = "认证失败" if isinstance(exc, paramiko.AuthenticationException) else "SSH 握手或连接失败（尚不能确定服务器封禁）"
            _pause_connections(reason)
            raise ConnectionPausedError(
                f"{reason}：{type(exc).__name__}: {exc}。已停止本次操作，并暂停新连接 {CONNECTION_PAUSE_SECONDS} 秒；不会自动重试。"
            ) from exc


def run_remote(config: dict[str, Any], command: str, timeout: int = 60) -> CommandResult:
    target = _target(config)
    wrapped = "bash -lc " + shlex.quote(command)
    if _uses_shared_client(config):
        with _borrow_client(config) as client:
            stdin, stdout, stderr = client.exec_command(wrapped, timeout=timeout)
            channel = stdout.channel
            deadline = time.monotonic() + timeout
            stdout_chunks: list[bytes] = []
            stderr_chunks: list[bytes] = []
            while not channel.exit_status_ready():
                while channel.recv_ready():
                    stdout_chunks.append(channel.recv(65536))
                while channel.recv_stderr_ready():
                    stderr_chunks.append(channel.recv_stderr(65536))
                if time.monotonic() >= deadline:
                    channel.close()
                    return CommandResult(
                        124,
                        b"".join(stdout_chunks).decode("utf-8", errors="replace"),
                        b"".join(stderr_chunks).decode("utf-8", errors="replace")
                        + f"\nTimed out after {timeout} seconds.\n",
                        ["paramiko", target, wrapped],
                    )
                time.sleep(0.05)
            while channel.recv_ready():
                stdout_chunks.append(channel.recv(65536))
            while channel.recv_stderr_ready():
                stderr_chunks.append(channel.recv_stderr(65536))
            exit_status = channel.recv_exit_status()
            channel.close()
            return CommandResult(
                exit_status,
                b"".join(stdout_chunks).decode("utf-8", errors="replace"),
                b"".join(stderr_chunks).decode("utf-8", errors="replace"),
                ["paramiko", target, wrapped],
            )

    command_args = _ssh_args(config) + [target, wrapped]
    return _run_local(command_args, timeout)


def upload_file(config: dict[str, Any], local_path: Path, remote_path: str) -> CommandResult:
    local_path = Path(local_path).resolve()
    if _uses_shared_client(config):
        try:
            with _borrow_client(config) as client:
                sftp = _session_sftp(client)
                sftp.put(str(local_path), remote_path)
            return CommandResult(0, f"Uploaded {local_path} -> {remote_path}\n", "", ["paramiko-sftp", str(local_path), remote_path])
        except Exception as exc:
            code = CONNECTION_PAUSED_EXIT if isinstance(exc, ConnectionPausedError) else 1
            return CommandResult(code, "", f"{type(exc).__name__}: {exc}\n", ["paramiko-sftp", str(local_path), remote_path])
    return _run_local(_ssh_args(config, scp=True) + [str(local_path), f"{_target(config)}:{remote_path}"], 600)


def download_file(
    config: dict[str, Any], remote_path: str, local_path: Path,
    progress_callback: Callable[[int, int], None] | None = None,
) -> CommandResult:
    local_path = Path(local_path).resolve()
    local_path.parent.mkdir(parents=True, exist_ok=True)
    if _uses_shared_client(config):
        try:
            with _borrow_client(config) as client:
                sftp = _session_sftp(client)
                # A broken transfer must not truncate a previously downloaded log.
                with tempfile.NamedTemporaryFile(dir=local_path.parent, prefix=".download_", delete=False) as handle:
                    temporary = Path(handle.name)
                try:
                    if progress_callback is None:
                        sftp.get(remote_path, str(temporary))
                    else:
                        sftp.get(remote_path, str(temporary), callback=progress_callback)
                    temporary.replace(local_path)
                finally:
                    temporary.unlink(missing_ok=True)
            if progress_callback is not None:
                size = local_path.stat().st_size
                progress_callback(size, size)
            return CommandResult(0, f"Downloaded {remote_path} -> {local_path}\n", "", ["paramiko-sftp", remote_path, str(local_path)])
        except Exception as exc:
            code = CONNECTION_PAUSED_EXIT if isinstance(exc, ConnectionPausedError) else 1
            return CommandResult(code, "", f"{type(exc).__name__}: {exc}\n", ["paramiko-sftp", remote_path, str(local_path)])
    if progress_callback is not None:
        progress_callback(0, 0)
    result = _run_local(_ssh_args(config, scp=True) + [f"{_target(config)}:{remote_path}", str(local_path)], 600)
    if result.returncode == 0 and progress_callback is not None:
        size = local_path.stat().st_size
        progress_callback(size, size)
    return result


def _run_local(command: list[str], timeout: int) -> CommandResult:
    # OpenSSH key login must honor the same pause as password login.
    # Do not allow switching authentication/IP to bypass a failed handshake.
    try:
        with _connection_gate():
            result = _run_local_unlocked(command, timeout)
            if result.returncode in (124, 255) or (
                result.returncode and any(fragment in result.stderr.lower() for fragment in (
                    "permission denied (", "connection closed", "connection reset",
                    "connection timed out", "connection refused", "kex_exchange_identification",
                    "ssh_exchange_identification", "banner exchange", "host key verification failed",
                    "no route to host", "network is unreachable", "operation timed out",
                    "could not resolve hostname",
                ))
            ):
                _pause_connections("OpenSSH 连接失败或超时")
                return CommandResult(CONNECTION_PAUSED_EXIT, result.stdout,
                                     result.stderr + "\nSSH 连接失败，已暂停新连接；不自动重试。\n", command)
            return result
    except ConnectionPausedError as exc:
        return CommandResult(CONNECTION_PAUSED_EXIT, "", str(exc), command)


def _run_local_unlocked(command: list[str], timeout: int) -> CommandResult:
    try:
        env = os.environ.copy()
        env.pop("DFT_CLUSTER_PASSWORD", None)
        completed = subprocess.run(
            command,
            text=True,
            capture_output=True,
            check=False,
            timeout=timeout,
            env=env,
        )
        return CommandResult(completed.returncode, completed.stdout, completed.stderr, command)
    except subprocess.TimeoutExpired as exc:
        stdout = exc.stdout.decode("utf-8", errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        stderr = exc.stderr.decode("utf-8", errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
        return CommandResult(124, stdout, stderr + f"\nTimed out after {timeout} seconds.\n", command)
    except OSError as exc:
        return CommandResult(127, "", f"Could not run {command[0]}: {exc}\n", command)
