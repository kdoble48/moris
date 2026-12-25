from OCP.Message import Message


def silence_occ() -> None:
    """Stop Open CASCADE from printing to standard output, which carries JSON here and in MCP servers."""
    Message.DefaultMessenger_s().ChangePrinters().Clear()
