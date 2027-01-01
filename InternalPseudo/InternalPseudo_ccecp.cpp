#if INTERNAL_PP

#include <string>
#include <unordered_map>
#include <boost/algorithm/string.hpp>

#include "InternalPseudo.h"
#include "pseudo_list_ccecp.h"


// Returns the ccECP for an element in NWChem format or an empty string if there isn't one. If
// soft is true the ccECP-soft version is used for the elements that have one (Cr-Zn).
std::string GetInternalPseudo_ccecp(const char *symbol, bool soft)
{
    std::string lsym(symbol);
    boost::to_upper(lsym);
    if(soft)
    {
        auto it = CCECP_SOFT_FILES.find(lsym);
        if(it != CCECP_SOFT_FILES.end()) return it->second;
    }
    auto it = CCECP_FILES.find(lsym);
    if(it != CCECP_FILES.end()) return it->second;
    return std::string("");
}

bool HasInternalPseudo_ccecp_soft(const char *symbol)
{
    std::string lsym(symbol);
    boost::to_upper(lsym);
    return CCECP_SOFT_FILES.count(lsym) > 0;
}

#endif
