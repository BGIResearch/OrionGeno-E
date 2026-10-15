"""Pytest configuration and shared fixtures for OrionGeno tests."""

import pytest


@pytest.fixture
def learned_merge():
    from merge_fixtures import make_learned_request
    from oriongeno.merge import merge_annotation_files

    def run(request, **kwargs):
        return merge_annotation_files(make_learned_request(request, **kwargs))
    return run
