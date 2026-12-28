/*
 * FileRecordMergeMgr.h
 *
 *  Created on: Mar 19, 2014
 *      Author: nek3d
 */

#ifndef FILERECORDMERGEMGR_H_
#define FILERECORDMERGEMGR_H_

#include "FileRecordMgr.h"
#include "StrandQueue.h"

class FileRecordMergeMgr : public FileRecordMgr {

public:
	FileRecordMergeMgr(const string & filename);
	virtual ~FileRecordMergeMgr();

	//////////////////////////////////////////////////////////////////////////////////
	//
	// 			MERGED RECORDS
	//
	// This will give a single "meta" record containing "flattened" or merged records.
	//
	// Pass an empty RecordKeyVector. When done, will have a pair: 1st is the final merged record,
	//			second is list of constituent Records merged.
	//
	///////////////////////////////////////////////////////////////////////////////////

	Record *getNextRecord(RecordKeyVector *keyList = NULL);
	void deleteMergedRecord(RecordKeyVector &recList); // MUST use this method for cleanup!
	virtual void deleteRecord(const Record *record);
	virtual void deleteRecord(RecordKeyVector *keyList);

	bool eof();


	typedef enum { SAME_STRAND_FORWARD, //must all be forward strand
			SAME_STRAND_REVERSE, //must all be reverse strand
			SAME_STRAND_EITHER, //must be same strand, but can be either forward or reverse
			ANY_STRAND } //do no care about strand (Default value)
	WANTED_STRAND_TYPE;

	void setStrandType(WANTED_STRAND_TYPE strand) { _desiredStrand = strand; }
	void setMaxDistance(int maxDistance) { _maxDistance = maxDistance; }
	void setObeySplits(bool val) { _obeySplits = val; }

private:

	WANTED_STRAND_TYPE _desiredStrand;
	int _maxDistance;
	bool _obeySplits;
	StrandQueue _storedRecords;

	BlockMgr *_splitBlockMgr;
	RecordMgr *_splitRecordMgr;
	Record *_nextUnsplitRec;
	bool _splitRawEof;
	priority_queue<Record *, vector<Record *>, RecordPtrSortDescFunctor> _splitBlockQueue;

	bool useSplitBlocks() const;
	Record *getNextRawRecord();
	void enqueueSplitBlocks(Record *rawRec);
	Record *allocateOutputRecord();

	void deleteAllMergedItemsButKey(RecordKeyVector &recList);
	void addToStorage(Record *record);
	Record *tryToTakeFromStorage();
	Record *tryToTakeFromStorage(Record::strandType strand);
};


#endif /* FILERECORDMERGEMGR_H_ */
