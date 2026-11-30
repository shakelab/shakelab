"""Confined filesystem paths and structured WebUI artifact errors."""

from pathlib import Path, PureWindowsPath


class ArtifactError(ValueError):
    """An unavailable or invalid artifact."""

    def __init__(self, code: str, message: str, status: int) -> None:
        self.code = code
        self.status = status
        super().__init__(message)


def invalid_artifact() -> ArtifactError:
    return ArtifactError(
        "invalid_artifact", "Run artifact is invalid or unsafe.", 422,
    )


def missing_artifact() -> ArtifactError:
    return ArtifactError(
        "artifact_not_found", "Requested run artifact is unavailable.", 404,
    )


def confined_path(root: Path, relative: str) -> Path:
    """Reject absolute paths, traversal and descendant symbolic links.

    The configured root is trusted. This check is not a race-proof
    sandbox against hostile local filesystem writers.
    """
    if not isinstance(relative, str) or not relative:
        raise invalid_artifact()
    path = Path(relative)
    if (
        path.is_absolute() or PureWindowsPath(relative).drive
        or "\\" in relative or "\x00" in relative
        or not path.parts or ".." in path.parts
    ):
        raise invalid_artifact()
    try:
        root = root.resolve()
        target = root
        for part in path.parts:
            target = target / part
            if target.is_symlink():
                raise invalid_artifact()
        target.resolve().relative_to(root)
    except ArtifactError:
        raise
    except (ValueError, OSError, RuntimeError) as exc:
        raise invalid_artifact() from exc
    return target
