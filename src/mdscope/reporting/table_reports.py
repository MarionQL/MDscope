"""Integrity helpers shared by canonical vector publication."""
import hashlib
from pathlib import Path

def pdf_digest(path):
    """Validate readable PDF pages and return a streamed integrity digest."""
    path = Path(path)
    with path.open('rb') as handle:
        if handle.read(5) != b'%PDF-':
            raise ValueError(f'Invalid PDF header: {path}')
        handle.seek(max(0, path.stat().st_size - 1024))
        if not handle.read().rstrip().endswith(b'%%EOF'):
            raise ValueError(f'Invalid PDF trailer: {path}')
        handle.seek(0)
        from pypdf import PdfReader
        from pypdf.errors import PyPdfError
        try:
            reader = PdfReader(handle, strict=True)
            if reader.is_encrypted or not len(reader.pages):
                raise ValueError('Expected unencrypted PDF pages')
            for page in reader.pages:
                if len(page.mediabox) != 4:
                    raise ValueError('Invalid page media box')
                content = page.get_contents()
                if content is not None:
                    content.get_data()
        except (PyPdfError, KeyError, TypeError, IndexError, RecursionError) as exc:
            raise ValueError(f'Invalid PDF structure: {path}: {exc}') from exc
        handle.seek(0)
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def file_digest(path):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()

