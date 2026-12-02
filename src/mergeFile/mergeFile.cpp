/*
 * mergeFile.cpp
 *
 *  Created on: Apr 22, 2015
 *      Author: nek3d
 */

#include "mergeFile.h"

MergeFile::MergeFile(ContextMerge *context)
: ToolBase(context) {

}

MergeFile::~MergeFile() {

}

bool MergeFile::init()
{
	_frm = static_cast<FileRecordMergeMgr *>(upCast(_context)->getFile(0));
	return true;
}

bool MergeFile::findNext(RecordKeyVector &hits)
{
    while (!_frm->eof()) {
    	_frm->getNextRecord(&hits);
    	if (hits.getKey() == NULL) continue;
    	return true;
    }
    return false;

}

void MergeFile::processHits(RecordOutputMgr *outputMgr, RecordKeyVector &hits)
{
	if (hits.size() > 1) {
		// Zero-length input records are expanded for overlap tests, but the
		// merged output must report the original coordinates.
		CHRPOS start = (*hits.begin())->getStartPos() + (*hits.begin())->isZeroLength();
		CHRPOS end = (*hits.begin())->getEndPos() - (*hits.begin())->isZeroLength();
		bool hasZeroLength = false;
		for (RecordKeyVector::iterator_type it = hits.begin(); it != hits.end(); ++it) {
			const Record *record = *it;
			const bool zeroLength = record->isZeroLength();
			hasZeroLength = hasZeroLength || zeroLength;
			start = min(start, record->getStartPos() + zeroLength);
			end = max(end, record->getEndPos() - zeroLength);
		}
		if (hasZeroLength) {
			Record *key = hits.getKey();
			key->setStartPos(start);
			key->setEndPos(end);
			key->setZeroLength(false);
		}
	}
	outputMgr->printRecord(hits.getKey(), upCast(_context)->getColumnOpsVal(hits));

}

void MergeFile::cleanupHits(RecordKeyVector &hits)
{
	_frm->deleteMergedRecord(hits);
}

