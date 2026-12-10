"""Serve manifest-verified frontend resources and SPA routes over ASGI."""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import PurePosixPath
import re

from starlette.types import Receive, Scope, Send

from encode_pipeline.frontend_assets import AssetRecord, VerifiedFrontendAssets


_SAFE_ROUTE_SEGMENT = re.compile(r"^[0-9A-Za-z][0-9A-Za-z._~:@+-]{0,255}$")
_CONTENT_TYPES = {
    ".css": "text/css; charset=utf-8",
    ".gif": "image/gif",
    ".html": "text/html; charset=utf-8",
    ".ico": "image/x-icon",
    ".jpeg": "image/jpeg",
    ".jpg": "image/jpeg",
    ".js": "text/javascript; charset=utf-8",
    ".json": "application/json; charset=utf-8",
    ".png": "image/png",
    ".svg": "image/svg+xml",
    ".txt": "text/plain; charset=utf-8",
    ".webp": "image/webp",
    ".woff": "font/woff",
    ".woff2": "font/woff2",
}
# Track reads and policy violation reports stay on the platform origin.
_CSP_REPORT_PATH = "csp-report"
_CSP_REPORT_LIMIT = 8192
_CONNECT_SRC = b"connect-src 'self'; report-uri /csp-report"
_SECURITY_HEADERS = (
    (b"content-security-policy", _CONNECT_SRC),
    (b"permissions-policy", b"camera=(), microphone=(), geolocation=()"),
    (b"referrer-policy", b"no-referrer"),
    (b"x-content-type-options", b"nosniff"),
    (b"x-frame-options", b"DENY"),
)
_VIEWER_DOCUMENT = "viewer.html"


def _security_headers(path: str) -> tuple[tuple[bytes, bytes], ...]:
    """Keep the platform unframed. The viewer document may be framed by this origin."""

    if path != _VIEWER_DOCUMENT:
        return _SECURITY_HEADERS
    policy = _CONNECT_SRC + b"; frame-ancestors 'self'"
    return tuple(
        (name, policy if name == b"content-security-policy" else value)
        if name != b"x-frame-options"
        else (name, b"SAMEORIGIN")
        for name, value in _SECURITY_HEADERS
    )


class ManifestStaticApplication:
    """Serve only manifest-enumerated bytes plus bounded SPA navigation routes."""

    def __init__(self, assets: VerifiedFrontendAssets) -> None:
        self.assets = assets
        self._records: Mapping[str, AssetRecord] = {
            item.path: item for item in assets.manifest.files
        }

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        if scope["type"] == "websocket":
            await send({"type": "websocket.close", "code": 1008})
            return
        if scope["type"] != "http":
            return
        if str(scope.get("path", "")).startswith("/api/"):
            await self._plain(
                send, 404, b"Not found.\n", head=scope.get("method") == "HEAD"
            )
            return
        method = str(scope.get("method", "")).upper()
        if method == "POST" and _request_asset_path(scope) == _CSP_REPORT_PATH:
            await self._discard_csp_report(receive, send)
            return
        if method not in {"GET", "HEAD"}:
            await self._plain(
                send,
                405,
                b"Method not allowed.\n",
                extra_headers=((b"allow", b"GET, HEAD"),),
                head=method == "HEAD",
            )
            return

        requested = _request_asset_path(scope)
        if requested is None:
            await self._plain(send, 404, b"Not found.\n", head=method == "HEAD")
            return
        if requested not in self.assets.content:
            if not _spa_navigation(requested, scope):
                await self._plain(
                    send,
                    404,
                    b"Not found.\n",
                    head=method == "HEAD",
                )
                return
            requested = self.assets.manifest.entrypoint

        content = self.assets.content[requested]
        record = self._records[requested]
        etag = f'"{record.sha256}"'.encode("ascii")
        if _header(scope, b"if-none-match") == etag:
            await send(
                {
                    "type": "http.response.start",
                    "status": 304,
                    "headers": (
                        (b"etag", etag),
                        (b"cache-control", _cache_control(requested)),
                        *_security_headers(requested),
                    ),
                }
            )
            await send({"type": "http.response.body", "body": b""})
            return

        headers = (
            (b"content-type", _content_type(requested).encode("ascii")),
            (b"content-length", str(len(content)).encode("ascii")),
            (b"cache-control", _cache_control(requested)),
            (b"etag", etag),
            *_security_headers(requested),
        )
        await send({"type": "http.response.start", "status": 200, "headers": headers})
        await send(
            {
                "type": "http.response.body",
                "body": b"" if method == "HEAD" else content,
            }
        )

    async def _plain(
        self,
        send: Send,
        status_code: int,
        content: bytes,
        *,
        extra_headers: tuple[tuple[bytes, bytes], ...] = (),
        head: bool = False,
    ) -> None:
        headers = (
            (b"content-type", b"text/plain; charset=utf-8"),
            (b"content-length", str(len(content)).encode("ascii")),
            (b"cache-control", b"no-store"),
            *_SECURITY_HEADERS,
            *extra_headers,
        )
        await send(
            {
                "type": "http.response.start",
                "status": status_code,
                "headers": headers,
            }
        )
        await send(
            {
                "type": "http.response.body",
                "body": b"" if head else content,
            }
        )

    async def _discard_csp_report(self, receive: Receive, send: Send) -> None:
        """Drop a browser CSP report without echoing or retaining its body."""

        remaining = _CSP_REPORT_LIMIT
        while True:
            message = await receive()
            if message["type"] != "http.request":
                break
            body = message.get("body", b"")
            if isinstance(body, (bytes, bytearray)):
                remaining -= len(body)
            if remaining < 0 or not message.get("more_body", False):
                break
        await send(
            {
                "type": "http.response.start",
                "status": 204,
                "headers": (
                    (b"content-length", b"0"),
                    (b"cache-control", b"no-store"),
                    *_SECURITY_HEADERS,
                ),
            }
        )
        await send({"type": "http.response.body", "body": b""})


def _header(scope: Scope, name: bytes) -> bytes | None:
    for observed_name, value in scope.get("headers", ()):
        if observed_name.lower() == name:
            return value
    return None


def _request_asset_path(scope: Scope) -> str | None:
    path = scope.get("path")
    if not isinstance(path, str) or not path.startswith("/"):
        return None
    if any(ord(character) < 32 or ord(character) == 127 for character in path):
        return None
    relative = path[1:]
    if relative == "":
        return "index.html"
    if (
        relative.startswith("/")
        or relative.endswith("/")
        or "//" in relative
        or "\\" in relative
    ):
        return None
    parts = PurePosixPath(relative).parts
    if any(part in {"", ".", ".."} for part in parts):
        return None
    return relative


def _spa_navigation(path: str, scope: Scope) -> bool:
    accept = _header(scope, b"accept")
    if accept is not None and b"text/html" not in accept and b"*/*" not in accept:
        return False
    parts = path.split("/")
    if any(_SAFE_ROUTE_SEGMENT.fullmatch(part) is None for part in parts):
        return False
    if (
        parts == ["catalog"]
        or parts == ["workflows"]
        or parts == ["runs"]
        or parts == ["artifacts"]
    ):
        return True
    if parts[0] == "workflows":
        return len(parts) == 2 or (
            len(parts) == 3 and parts[2] in {"new-run", "configuration-drafts"}
        )
    if parts[0] == "runs":
        return len(parts) == 2
    if parts[0] == "artifacts":
        return len(parts) == 3
    return False


def _content_type(path: str) -> str:
    return _CONTENT_TYPES.get(
        PurePosixPath(path).suffix.lower(), "application/octet-stream"
    )


def _cache_control(path: str) -> bytes:
    if path.startswith("assets/"):
        return b"public, max-age=31536000, immutable"
    if path in {"index.html", "viewer.html"}:
        return b"no-cache"
    return b"public, max-age=3600"
