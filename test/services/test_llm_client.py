"""Tests for the provider-neutral LLM client."""

from __future__ import annotations

import asyncio


from encode_pipeline.services.llm_client import (
    LLMClient,
    LLMMessage,
    LLMResponse,
    MockLLMClient,
    ToolCall,
    ToolDefinition,
)


def _run(
    client: LLMClient, messages: list[LLMMessage], tools: list[ToolDefinition]
) -> LLMResponse:
    return asyncio.run(client.complete(messages, tools))


def test_mock_llm_client_returns_configured_text_deterministically():
    client = MockLLMClient(response_text="hello")
    response = _run(client, [], [])
    assert response.content == "hello"
    assert response.tool_calls == ()


def test_mock_llm_client_returns_configured_tool_calls():
    calls = [ToolCall(name="explain_issues", arguments={"issue_codes": ["FRIP_LOW"]})]
    client = MockLLMClient(response_text="ok", tool_calls=calls)
    response = _run(client, [], [])
    assert response.content == "ok"
    assert len(response.tool_calls) == 1
    assert response.tool_calls[0].name == "explain_issues"
    assert response.tool_calls[0].arguments == {"issue_codes": ["FRIP_LOW"]}


def test_llm_response_defaults_to_empty_tool_calls():
    response = LLMResponse(content="just text")
    assert response.tool_calls == ()
