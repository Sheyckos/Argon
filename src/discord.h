#pragma once
#include <string>

// Discord Rich Presence: shows Argon on the user's Discord profile, over Discord's local pipe.
// Strings are UTF-8. Nothing here can stall the app, and it does nothing if Discord isn't running.

// Starts the background connection. It lasts until the process ends, which also clears the status on Discord.
void discordStart();
// The line under the name on Discord. Empty shows the name only.
void discordSetDetails(const std::string& details);
// For the log: "waiting for Discord", "connected", or Discord's reason for refusing.
std::string discordStatus();
// One connection, one status, then closes. Returns 0 if Discord accepted it, 1 if it refused, 2 if it isn't running.
int discordCheck(const std::string& details, std::string& reply);
