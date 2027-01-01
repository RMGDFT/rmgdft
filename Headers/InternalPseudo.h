#pragma once
#ifndef RMG_InternalPseudo_H
#define RMG_InternalPseudo_H 1

typedef unsigned char * compressed_pp;

std::string GetInternalPseudo(const char *symbol);
std::string GetInternalPseudo_sg15(const char *symbol);
std::string GetInternalPseudo_uspp(const char *symbol);
std::string GetInternalPseudo_ncpp_stringent(const char *symbol);
std::string GetInternalPseudo_ncpp_standard(const char *symbol);
std::string GetInternalPseudo_ccecp(const char *symbol, bool soft);
bool HasInternalPseudo_ccecp_soft(const char *symbol);

#endif
